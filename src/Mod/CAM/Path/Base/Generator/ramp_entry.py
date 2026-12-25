# SPDX-License-Identifier: LGPL-2.1-or-later
# SPDX-FileNotice: Part of the FreeCAD project.

################################################################################
#                                                                              #
#   FreeCAD is free software: you can redistribute it and/or modify            #
#   it under the terms of the GNU Lesser General Public License as             #
#   published by the Free Software Foundation, either version 2.1              #
#   of the License, or (at your option) any later version.                     #
#                                                                              #
#   FreeCAD is distributed in the hope that it will be useful,                 #
#   but WITHOUT ANY WARRANTY; without even the implied warranty                #
#   of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.                    #
#   See the GNU Lesser General Public License for more details.                #
#                                                                              #
#   You should have received a copy of the GNU Lesser General Public           #
#   License along with FreeCAD. If not, see https://www.gnu.org/licenses       #
#                                                                              #
################################################################################

import Path
from Path.Geom import isRoughly, isStrictlyGreater, pointsCoincide

import math

if False:
    Path.Log.setLevel(Path.Log.Level.DEBUG, Path.Log.thisModule())
    Path.Log.trackModule(Path.Log.thisModule())
else:
    Path.Log.setLevel(Path.Log.Level.INFO, Path.Log.thisModule())

_CMD_MOVE_ALL = frozenset(Path.Geom.CmdMoveAll)
_CMD_MOVE_STRAIGHT = frozenset(Path.Geom.CmdMoveStraight)
_CMD_MOVE_ARC = frozenset(Path.Geom.CmdMoveArc)
_CMD_MOVE_CW = frozenset(Path.Geom.CmdMoveCW)
_CMD_MOVE_CCW = frozenset(Path.Geom.CmdMoveCCW)
_CMD_MOVE_MILL = frozenset(Path.Geom.CmdMoveMill)
_CMD_MOVE_RAPID = frozenset(Path.Geom.CmdMoveRapid)


class SparseZMap:
    """Lightweight sparse 2.5D height map for tracking previously cleared stock Z.

    Uses a discrete circular cutter footprint of radius `tool_radius` on a grid
    of spacing `cell_size`. Both recording and querying use the exact same disk
    footprint, making repeated/concentric passes exact while any lateral shift
    into uncut stock conservatively returns `default_z`.
    """

    __slots__ = ("tool_radius", "cell_size", "inv_cell", "default_z", "cells", "disk_offsets")

    def __init__(self, tool_radius=1.0, default_z=float("inf"), cell_size=None):
        r = max(0.1, float(tool_radius))
        cs = max(0.5, r * 0.75) if cell_size is None else max(0.1, float(cell_size))
        self.tool_radius = r
        self.cell_size = cs
        self.inv_cell = 1.0 / cs
        self.default_z = default_z
        self.cells = {}

        # Precompute integer grid offsets inside the cutter disk
        n = int(math.ceil(r / cs))
        r_sq = r * r + 1e-9
        offsets = []
        for dx in range(-n, n + 1):
            wx = dx * cs
            wx_sq = wx * wx
            for dy in range(-n, n + 1):
                wy = dy * cs
                if wx_sq + wy * wy <= r_sq:
                    offsets.append((dx, dy))
        if not offsets:
            offsets.append((0, 0))
        self.disk_offsets = tuple(offsets)

    def _stamp(self, x, y, z):
        inv = self.inv_cell
        ix = int(math.floor(x * inv + 0.5))
        iy = int(math.floor(y * inv + 0.5))
        cells = self.cells
        for dx, dy in self.disk_offsets:
            key = (ix + dx, iy + dy)
            prev = cells.get(key)
            if prev is None or z < prev:
                cells[key] = z

    def record_edge(self, edge):
        """Record cleared material along a cutting edge (G1/G2/G3 only)."""
        if not (edge.is_line or edge.is_arc):
            return
        sp = edge.start_point
        ep = edge.end_point
        if math.isnan(sp[0]) or math.isnan(sp[1]) or math.isnan(sp[2]):
            return
        if math.isnan(ep[0]) or math.isnan(ep[1]) or math.isnan(ep[2]):
            return

        if sp[2] >= self.default_z and ep[2] >= self.default_z:
            return

        length = edge.xy_length or 0.0
        if length < 1e-6:
            self._stamp(ep[0], ep[1], min(sp[2], ep[2]))
            return

        n_steps = max(1, int(math.ceil(length * self.inv_cell)))
        z0 = sp[2]
        dz = ep[2] - z0

        if edge.is_line:
            x0, y0 = sp[0], sp[1]
            dx = ep[0] - x0
            dy = ep[1] - y0
            inv_n = 1.0 / n_steps
            for s in range(n_steps + 1):
                t = s * inv_n
                self._stamp(x0 + dx * t, y0 + dy * t, z0 + dz * t)
        else:
            cx, cy = edge.center_xy
            r = edge.radius
            sa = edge.start_angle
            da = edge.end_angle - sa
            inv_n = 1.0 / n_steps
            for s in range(n_steps + 1):
                t = s * inv_n
                ang = sa + da * t
                self._stamp(cx + r * math.cos(ang), cy + r * math.sin(ang), z0 + dz * t)

    def query_disk_max_z(self, x, y):
        """Return the highest (most conservative) uncut Z inside the cutter disk at (x, y)."""
        inv = self.inv_cell
        ix = int(math.floor(x * inv + 0.5))
        iy = int(math.floor(y * inv + 0.5))
        cells = self.cells
        default_z = self.default_z
        max_z = -float("inf")
        for dx, dy in self.disk_offsets:
            z = cells.get((ix + dx, iy + dy), default_z)
            if z > max_z:
                max_z = z
                if max_z >= default_z:
                    return default_z
        return max_z

    def query_ramp_surface_z(self, plunge_xy, rampedges=None, max_samples=48):
        """Return the conservative surface Z at the plunge point and along `rampedges`.

        Checks both the vertical plunge disk and sampled points along the upcoming
        ramp path so cross-region moves or stepped pockets never plunge or side-enter
        into uncut stock.
        """
        default_z = self.default_z
        max_z = self.query_disk_max_z(plunge_xy[0], plunge_xy[1])
        if max_z >= default_z or not rampedges:
            return max_z

        total_len = sum(e.xy_length for e in rampedges if e.xy_length)
        if total_len < 1e-6:
            return max_z

        sample_step = max(self.cell_size, total_len / max_samples)
        for edge in rampedges:
            elen = edge.xy_length or 0.0
            if elen < 1e-6:
                continue
            n = max(1, int(math.ceil(elen / sample_step)))
            inv_n = 1.0 / n
            if edge.is_line:
                x0, y0 = edge.start_point[0], edge.start_point[1]
                dx = edge.end_point[0] - x0
                dy = edge.end_point[1] - y0
                for s in range(1, n + 1):
                    t = s * inv_n
                    z = self.query_disk_max_z(x0 + dx * t, y0 + dy * t)
                    if z > max_z:
                        max_z = z
                        if max_z >= default_z:
                            return default_z
            elif edge.is_arc:
                cx, cy = edge.center_xy
                r = edge.radius
                sa = edge.start_angle
                da = edge.end_angle - sa
                for s in range(1, n + 1):
                    t = s * inv_n
                    ang = sa + da * t
                    z = self.query_disk_max_z(cx + r * math.cos(ang), cy + r * math.sin(ang))
                    if z > max_z:
                        max_z = z
                        if max_z >= default_z:
                            return default_z
        return max_z


class RampEntry:
    r"""
    Generator ramp entry (optimized for small ramp angles & Z-Map air-cut elimination)

    Parameters:
    - commands:       List of Path.Command objects of closed profile / pocket
    - method:         0 - Helix, 1 - Ramp1, 2 - Ramp2, 3 - Ramp3, 4 - Ramp4
    - angle_rad:      Maximum angle of the ramp entry (radians)
    - pitch:          Maximum height for each helix turn (mm)
                      If angle_rad and pitch not set for Helix, create only one helix turn
    - tc:             Tool controller to apply feed rate (optional)
    - ignoreAbove:    Ramp will start from this height (optional, e.g. StartDepth)
                      Upper path will stay without modifications
    - useZMap:        If True, maintain a sparse 2.5D height map of previously machined
                      regions so plunges into already-cleared areas descend directly to
                      (cleared_z + rampClearance), while untouched regions (cross-region
                      PocketShape, stepped pockets) safely ramp from `ignoreAbove`.
    - toolRadius:     Cutter radius (mm) for Z-Map footprint. If None, inferred from `tc`.
    - maxRampDepth:   Optional legacy fallback max vertical ramp distance (mm) when
                      `useZMap` is False. Ignored when `useZMap=True` so Z-Map safety
                      is never overridden.
    - rampClearance:  Safety clearance (mm) above cleared surface before engaging ramp
                      (default 0.5 mm).
    - rapidToRamp:    If True, use rapid move (G0) for the cleared vertical approach above
                      ramp start Z; if False (default), keep feed plunge (G1 at VertFeed).
    """

    def __init__(
        self,
        commands,
        method=0,
        angle_rad=None,
        pitch=None,
        tc=None,
        ignoreAbove=None,
        useZMap=False,
        toolRadius=None,
        maxRampDepth=None,
        rampClearance=0.5,
        rapidToRamp=False,
    ):
        self.commands = commands
        self.method = method
        self.angle = angle_rad
        self.pitch = pitch
        self.tc = tc
        self.ignoreAbove = ignoreAbove
        self.useZMap = bool(useZMap)
        self.toolRadius = toolRadius
        self.maxRampDepth = maxRampDepth
        self.rampClearance = rampClearance
        self.rapidToRamp = rapidToRamp
        self.zmap = None
        self.checks()

    def _resolveToolRadius(self):
        if self.toolRadius is not None:
            return float(self.toolRadius)
        if self.tc is not None:
            tool = getattr(self.tc, "Tool", None)
            diam = getattr(tool, "Diameter", None)
            if diam is not None:
                val = getattr(diam, "Value", diam)
                if isinstance(val, (int, float)) and val > 0:
                    return float(val) * 0.5
        return 1.0

    def checks(self):
        if any(not isinstance(cmd, Path.Command) for cmd in self.commands[:10]):
            raise TypeError("'commands' must be a list of Path.Command objects")

        if not isinstance(self.method, int):
            raise TypeError("'method' must be a int")

        if self.method < 0 or self.method > 4:
            raise ValueError("'method' must be 0, 1, 2, 3 or 4")

        if self.angle is not None:
            if not isinstance(self.angle, (float, int)):
                raise TypeError("'angle' must be a int or float")
            if self.angle < 0:
                raise ValueError("'angle' < 0")

        if self.pitch is not None:
            if not isinstance(self.pitch, (float, int)):
                raise TypeError("'pitch' must be a int or float")
            if self.pitch < 0:
                raise ValueError("'pitch' < 0")

        if self.tc is not None:
            if not getattr(self.tc, "Proxy", None) or not isinstance(
                self.tc.Proxy, Path.Tool.Controller.ToolController
            ):
                raise TypeError("'tc' must be a tool controller object")
            Path.Log.debug(f"tool controller: {self.tc.Name}")
            if not self.tc.HorizFeed.Value:
                raise ValueError("'HorizFeed' is 0")
            if not self.tc.VertFeed.Value:
                raise ValueError("'VertFeed' is 0")
            if not self.tc.RampFeed.Value:
                raise ValueError("'RampFeed' is 0")

        if self.ignoreAbove is not None and not isinstance(self.ignoreAbove, (float, int)):
            raise TypeError("'ignoreAbove' must be a int or float")

        if self.toolRadius is not None:
            if not isinstance(self.toolRadius, (float, int)) or self.toolRadius <= 0:
                raise ValueError("'toolRadius' must be a positive number")

        if self.maxRampDepth is not None:
            if not isinstance(self.maxRampDepth, (float, int)):
                raise TypeError("'maxRampDepth' must be a int or float")
            if self.maxRampDepth <= 0:
                raise ValueError("'maxRampDepth' must be > 0")

        if self.rampClearance is not None:
            if not isinstance(self.rampClearance, (float, int)):
                raise TypeError("'rampClearance' must be a int or float")
            if self.rampClearance < 0:
                raise ValueError("'rampClearance' < 0")

    def generate(self):
        edges = []
        min_z = float("nan")
        last_params = {}
        nan3 = (float("nan"), float("nan"), float("nan"))

        for cmd in self.commands:
            name = cmd.Name
            params = cmd.Parameters
            if (
                name in _CMD_MOVE_ALL
                and edges
                and name == edges[-1].cmd_name
                and all(last_params.get(k, None) == v for k, v in params.items())
            ):
                continue

            start_point = edges[-1].end_point if edges else nan3
            edge = AnnotatedGCode(name, dict(params), cmd.Annotations, start_point)
            last_params.update(params)
            ez = edge.end_point[2]
            if not math.isnan(ez):
                min_z = ez if math.isnan(min_z) or ez < min_z else min_z

            if (
                edges
                and edge.is_line
                and edges[-1].is_line
                and edges[-1].xy_length < 1e-6
                and edge.xy_length < 1e-6
                and edges[-1].end_point[2] < edges[-1].start_point[2]
                and edge.end_point[2] < edge.start_point[2]
            ):  # combine consecutive vertical plunge commands
                edges[-1] = AnnotatedGCode(
                    name, dict(params), cmd.Annotations, edges[-1].start_point
                )
                continue

            edges.append(edge)

        self.edges = edges
        self.min_z = min_z

        if self.useZMap:
            default_z = self.ignoreAbove if self.ignoreAbove is not None else float("inf")
            self.zmap = SparseZMap(tool_radius=self._resolveToolRadius(), default_z=default_z)
        else:
            self.zmap = None

        if self.method:
            outedges = self.generateRamps()
        else:
            outedges = self.generateHelix()

        return self.createCommands(outedges)

    def _record_edges(self, edges_seq):
        zmap = self.zmap
        if zmap is None:
            return
        for e in edges_seq:
            zmap.record_edge(e)

    def _effectiveRampStartZ(self, edge, rampedges=None):
        """Determine the safe Z height where ramping should begin."""
        z0, z1 = edge.start_point[2], edge.end_point[2]
        ramp_start_z = z0

        if self.ignoreAbove is not None and ramp_start_z > self.ignoreAbove:
            ramp_start_z = self.ignoreAbove

        clearance = self.rampClearance or 0.0

        if self.zmap is not None:
            surface_z = self.zmap.query_ramp_surface_z(edge.start_point, rampedges)
            if not math.isinf(surface_z):
                zmap_start = surface_z + clearance
                if zmap_start < ramp_start_z:
                    ramp_start_z = zmap_start
        elif self.maxRampDepth is not None:
            local_start = z1 + self.maxRampDepth + clearance
            if local_start < ramp_start_z:
                ramp_start_z = local_start

        return ramp_start_z

    def processIgnoreAbove(self, edge, rampedges=None):
        """Split a plunge edge into (vertical_approach_edge, ramp_edge)."""
        if self.ignoreAbove is None and self.zmap is None and self.maxRampDepth is None:
            return None, edge

        z0, z1 = edge.start_point[2], edge.end_point[2]
        ramp_start_z = self._effectiveRampStartZ(edge, rampedges)

        if z1 >= ramp_start_z or isRoughly(z1, ramp_start_z):
            return edge, None

        if ramp_start_z < z0 and not isRoughly(z0, ramp_start_z):
            approach = edge.clone(z0, ramp_start_z)
            if self.rapidToRamp and approach.cmd_name in _CMD_MOVE_STRAIGHT:
                approach.cmd_name = "G0"
                approach.params.pop("F", None)
            ramp_part = edge.clone(ramp_start_z, z1)
            return approach, ramp_part

        return None, edge

    def generateHelix(self):
        edges = self.edges
        Path.Log.debug(f"Minimum Z in this path is {self.min_z}")
        outedges = []
        n_edges = len(edges)
        zmap = self.zmap
        i = 0
        while i < n_edges:
            edge = edges[i]
            if (
                (edge.is_line or edge.is_arc)
                and edge.xy_length < 1e-6
                and edge.end_point[2] < edge.start_point[2]
            ):
                # Peek ahead to find closed XY loop first so Z-Map can inspect the full loop
                loopFound = False
                rampedges = []
                j = i + 1
                end_pt = edge.end_point
                while j < n_edges and not loopFound:
                    candidate = edges[j]
                    if abs(candidate.start_point[2] - candidate.end_point[2]) > 1e-6 or (
                        not candidate.is_line and not candidate.is_arc
                    ):
                        break
                    if pointsCoincide(end_pt, candidate.end_point):
                        loopFound = True
                    rampedges.append(candidate)
                    j += 1

                noramp_edge, ramp_plunge = self.processIgnoreAbove(
                    edge, rampedges if loopFound else None
                )
                if noramp_edge is not None:
                    outedges.append(noramp_edge)
                    if zmap is not None:
                        zmap.record_edge(noramp_edge)
                if ramp_plunge is None:
                    i += 1
                    continue

                if not loopFound:
                    Path.Log.info(
                        f"No suitable helix found, leaving as a plunge: {ramp_plunge.cmd_name}"
                    )
                    outedges.append(ramp_plunge)
                    if zmap is not None:
                        zmap.record_edge(ramp_plunge)
                else:
                    helix_edges = self.createHelix(rampedges, ramp_plunge.start_point[2])
                    outedges.extend(helix_edges)
                    if zmap is not None:
                        self._record_edges(helix_edges)
                    if not isRoughly(ramp_plunge.end_point[2], self.min_z):
                        i = j - 1
            else:
                outedges.append(edge)
                if zmap is not None:
                    zmap.record_edge(edge)
            i += 1

        return outedges

    def createHelix(self, rampedges, startZ):
        ramplen = sum(redge.xy_length for redge in rampedges)
        targetZ = rampedges[-1].end_point[2]
        rampheight = abs(startZ - targetZ)

        if ramplen <= 1e-9 or rampheight <= 1e-9:
            return [redge.clone(targetZ, targetZ) for redge in rampedges]

        num_loops_from_pitch = 1
        num_loops_from_angle = 1
        if self.pitch:
            num_loops_from_pitch = Path.Geom.ceil(rampheight / self.pitch)
        if self.angle:
            num_loops_from_angle = Path.Geom.ceil(rampheight / (ramplen * math.tan(self.angle)))

        num_loops = max(num_loops_from_pitch, num_loops_from_angle)
        total_len = ramplen * num_loops
        z_per_mm = rampheight / total_len

        n_seg = len(rampedges)
        outedges = []
        append = outedges.append
        curZ = startZ
        last_loop = num_loops - 1
        last_seg = n_seg - 1

        for loop_idx in range(num_loops):
            is_last_loop = loop_idx == last_loop
            for seg_idx, redge in enumerate(rampedges):
                if is_last_loop and seg_idx == last_seg:
                    newZ = targetZ
                else:
                    newZ = curZ - redge.xy_length * z_per_mm
                append(redge.clone(curZ, newZ))
                curZ = newZ

        return outedges

    def generateRamps(self):
        edges = self.edges
        outedges = []
        edgei = 0
        tan_angle = math.tan(self.angle)
        zmap = self.zmap

        while edgei < len(edges):
            edge = edges[edgei]
            if (
                (edge.is_line or edge.is_arc)
                and edge.xy_length < 1e-6
                and edge.end_point[2] < edge.start_point[2]
            ):
                # First collect candidate XY edges following the plunge (up to full plunge length)
                # so Z-Map can inspect the actual ramp path before deciding ramp_start_z.
                full_plungelen = abs(edge.start_point[2] - edge.end_point[2])
                full_proj = full_plungelen / tan_angle
                if self.method == 3:
                    full_proj *= 0.5

                n_edges = len(edges)
                all_xy_candidates = []
                i = edgei + 1
                acc_len = 0.0
                while i < n_edges:
                    candidate = edges[i]
                    if abs(candidate.start_point[2] - candidate.end_point[2]) > 1e-6 or (
                        not candidate.is_line and not candidate.is_arc
                    ):
                        break
                    all_xy_candidates.append(candidate)
                    acc_len += candidate.xy_length
                    if acc_len > full_proj:
                        break
                    i += 1

                noramp_edge, ramp_plunge = self.processIgnoreAbove(edge, all_xy_candidates)
                if noramp_edge is not None:
                    outedges.append(noramp_edge)
                    if zmap is not None:
                        zmap.record_edge(noramp_edge)
                if ramp_plunge is None:
                    edgei += 1
                    continue

                plungelen = abs(ramp_plunge.start_point[2] - ramp_plunge.end_point[2])
                projectionlen = plungelen / tan_angle
                if self.method == 3:
                    projectionlen *= 0.5

                # Trim candidate list to the actual (possibly shorter) projectionlen
                covered = False
                coveredlen = 0.0
                rampedges = []
                for candidate in all_xy_candidates:
                    rampedges.append(candidate)
                    coveredlen += candidate.xy_length
                    if coveredlen > projectionlen:
                        covered = True
                        break

                if not rampedges:
                    Path.Log.info("No suitable edges for ramping, plunge will remain as such")
                    outedges.append(ramp_plunge)
                    if zmap is not None:
                        zmap.record_edge(ramp_plunge)
                else:
                    if self.method == 1:
                        generated = self.createRampMethod1(
                            rampedges, ramp_plunge.start_point, projectionlen, self.angle
                        )
                    elif self.method == 2:
                        generated = self.createRampMethod2(
                            rampedges, ramp_plunge.start_point, projectionlen, self.angle
                        )
                    elif self.method == 4:
                        generated, edgei = self.createRampMethod4(
                            rampedges,
                            ramp_plunge.start_point,
                            projectionlen,
                            self.angle,
                            edgei,
                            edges,
                        )
                    else:
                        if not covered:
                            generated = self.createRampMethod1(
                                rampedges,
                                ramp_plunge.start_point,
                                projectionlen * 2.0,
                                self.angle,
                            )
                        else:
                            generated = self.createRampMethod3(
                                rampedges, ramp_plunge.start_point, projectionlen, self.angle
                            )
                    outedges.extend(generated)
                    if zmap is not None:
                        self._record_edges(generated)
            else:
                outedges.append(edge)
                if zmap is not None:
                    zmap.record_edge(edge)
            edgei += 1
        return outedges

    def _createRampHelper(
        self, rampedges, p0, projectionlen, rampangle, loop=False, remaining=None
    ):
        ramp = []
        reset = []
        n_ramp = len(rampedges)
        reversed_cache = [None] * n_ramp

        def get_reversed(idx):
            rev = reversed_cache[idx]
            if rev is None:
                rev = rampedges[idx].clone(reverse=True)
                reversed_cache[idx] = rev
            return rev

        tan_angle = math.tan(rampangle)
        rampremaining = projectionlen
        z = p0[2]
        goingForward = True
        i = 0
        append_ramp = ramp.append

        while rampremaining > 0:
            redge = rampedges[i] if goingForward else get_reversed(i - 1)
            seg_len = redge.xy_length

            if seg_len > rampremaining:
                split_first, split_remaining = redge.split(rampremaining)
                append_ramp(split_first.clone(z_start=z))
                if goingForward:
                    reset.append(split_first.clone(reverse=True))
                    if remaining is not None:
                        remaining.append(split_remaining)
                        remaining.append(i)
                else:
                    reset.append(split_remaining)
                    i -= 1
                    if remaining is not None:
                        remaining.append(split_first.clone(reverse=True))
                        remaining.append(i)
                break
            else:
                new_z = z - seg_len * tan_angle
                append_ramp(redge.clone(z, new_z))
                z = new_z
                rampremaining -= seg_len
                i = i + 1 if goingForward else i - 1
                if i == 0:
                    goingForward = True
                if i == n_ramp:
                    if not loop:
                        goingForward = False
                    else:
                        i = 0

        while i >= 1:
            reset.append(get_reversed(i - 1))
            i -= 1

        return ramp, reset

    def createRampMethod1(self, rampedges, p0, projectionlen, rampangle):
        ramp, reset = self._createRampHelper(rampedges, p0, projectionlen, rampangle)
        return ramp + reset

    def createRampMethod2(self, rampedges, p0, projectionlen, rampangle):
        r1_rampedges = [redge.clone(p0[2], p0[2]) for redge in rampedges]
        r1_p0 = rampedges[0].start_point
        r1_result = self.createRampMethod1(r1_rampedges, r1_p0, projectionlen, -rampangle)
        return [redge.clone(reverse=True) for redge in reversed(r1_result)]

    def createRampMethod3(self, rampedges, p0, projectionlen, rampangle):
        z_half = (p0[2] + rampedges[0].start_point[2]) * 0.5
        two_z_half = 2.0 * z_half
        r1_rampedges = [redge.clone(z_half, z_half) for redge in rampedges]
        ramp, _ = self._createRampHelper(r1_rampedges, p0, projectionlen, rampangle)
        ramp_back = [
            redge.clone(
                two_z_half - redge.start_point[2],
                two_z_half - redge.end_point[2],
                reverse=True,
            )
            for redge in reversed(ramp)
        ]
        return ramp + ramp_back

    def createRampMethod4(self, rampedges, p0, projectionlen, rampangle, edgei, edges):
        start = rampedges[0].start_point
        loop = pointsCoincide(start, rampedges[-1].end_point)
        remaining = []

        ramp, reset = self._createRampHelper(
            rampedges, p0, projectionlen, rampangle, loop, remaining
        )
        if remaining:
            ramp.append(remaining[0])
            edgei += remaining[1] + 1

        if isStrictlyGreater(start[2], self.min_z):
            return ramp, edgei

        loop_end = next(
            (
                idx
                for idx in range(len(edges) - 1, edgei, -1)
                if pointsCoincide(edges[idx].end_point, start)
            ),
            None,
        )

        if loop_end is None:
            return ramp, edgei

        def is_retract(edge):
            return (
                edge.cmd_name in _CMD_MOVE_RAPID
                and (z := edge.params.get("Z")) is not None
                and isStrictlyGreater(z, start[2])
            )

        if loop_end + 1 >= len(edges) or not is_retract(edges[loop_end + 1]):
            Path.Log.info("Expected a retract move after the loop, will not extend the loop")
            return ramp, edgei

        for k in ("X", "Y"):
            edges[loop_end + 1].params.pop(k, None)

        reset_fwd = [redge.clone(reverse=True) for redge in reversed(reset)]
        edges[loop_end + 1 : loop_end + 1] = reset_fwd

        nxy = next(
            (
                edge
                for edge in edges[loop_end + 1 + len(reset_fwd) + 1 :]
                if ("X" in edge.params or "Y" in edge.params)
            ),
            None,
        )
        if nxy is not None:
            nxy.params = {"X": nxy.end_point[0], "Y": nxy.end_point[1]} | nxy.params

        return ramp, edgei

    def createCommands(self, edges):
        outCommands = []
        append = outCommands.append
        lastX = lastY = lastZ = 0.0

        tc = self.tc
        if tc is not None:
            horiz_feed = tc.HorizFeed.Value
            vert_feed = tc.VertFeed.Value
            ramp_feed = tc.RampFeed.Value
            vert_rapid = tc.VertRapid.Value
            horiz_rapid = tc.HorizRapid.Value
        else:
            horiz_feed = vert_feed = ramp_feed = vert_rapid = horiz_rapid = 0.0

        cmd_ctor = Path.Command

        for edge in edges:
            name = edge.cmd_name
            params = edge.params
            x = params.get("X", lastX)
            y = params.get("Y", lastY)
            z = params.get("Z", lastZ)

            if tc is not None:
                if name in _CMD_MOVE_MILL:
                    if abs(lastZ - z) > 1e-6:
                        if abs(x - lastX) < 1e-6 and abs(y - lastY) < 1e-6:
                            params["F"] = vert_feed
                        else:
                            params["F"] = ramp_feed
                    else:
                        params["F"] = horiz_feed
                elif name in _CMD_MOVE_RAPID:
                    if abs(lastZ - z) > 1e-6 and vert_rapid:
                        params["F"] = vert_rapid
                    elif horiz_rapid:
                        params["F"] = horiz_rapid

            lastX, lastY, lastZ = x, y, z

            outCommand = cmd_ctor(name, params)
            if edge.annotations:
                outCommand.Annotations = edge.annotations
            append(outCommand)

        return outCommands


class AnnotatedGCode:
    """Lightweight representation of a G-code move.

    Defers C++ Path.Command instantiation until final output in createCommands(),
    avoiding repeated Python<->C++ boundary crossings during cloning/splitting.
    """

    __slots__ = (
        "start_point",
        "end_point",
        "cmd_name",
        "params",
        "annotations",
        "is_line",
        "is_arc",
        "xy_length",
        "center_xy",
        "start_angle",
        "end_angle",
        "radius",
    )

    def __init__(self, cmd_name, params, annotations, start_point, _skip_geom=False):
        self.start_point = start_point
        self.cmd_name = cmd_name
        self.params = params
        self.annotations = annotations

        if _skip_geom:
            return

        ex = params.get("X", start_point[0])
        ey = params.get("Y", start_point[1])
        ez = params.get("Z", start_point[2])
        self.end_point = (ex, ey, ez)
        self.is_line = cmd_name in _CMD_MOVE_STRAIGHT
        self.is_arc = cmd_name in _CMD_MOVE_ARC
        self.xy_length = None
        self.center_xy = None
        self.start_angle = 0.0
        self.end_angle = 0.0
        self.radius = 0.0

        if self.is_line:
            dx = start_point[0] - ex
            dy = start_point[1] - ey
            self.xy_length = math.hypot(dx, dy)
        elif self.is_arc:
            cx = start_point[0] + params.get("I", 0.0)
            cy = start_point[1] + params.get("J", 0.0)
            self.center_xy = (cx, cy)
            sa = math.atan2(start_point[1] - cy, start_point[0] - cx)
            ea = math.atan2(ey - cy, ex - cx)
            if cmd_name in _CMD_MOVE_CCW and ea <= sa:
                ea += 2.0 * math.pi
            elif cmd_name in _CMD_MOVE_CW and ea >= sa:
                ea -= 2.0 * math.pi
            self.start_angle = sa
            self.end_angle = ea
            self.radius = math.hypot(start_point[0] - cx, start_point[1] - cy)
            self.xy_length = self.radius * abs(ea - sa)

    def clone(self, z_start=None, z_end=None, reverse=False):
        """Fast shallow copy at given z height without constructing Path.Command."""
        sp = self.start_point
        ep = self.end_point
        zs = sp[2] if z_start is None else z_start
        ze = ep[2] if z_end is None else z_end

        other = AnnotatedGCode.__new__(AnnotatedGCode)
        other.is_line = self.is_line
        other.is_arc = self.is_arc
        other.xy_length = self.xy_length
        other.center_xy = self.center_xy
        other.radius = self.radius
        other.annotations = self.annotations

        other_params = self.params.copy()
        other_name = self.cmd_name

        if reverse:
            other.start_point = (ep[0], ep[1], ze)
            other.end_point = (sp[0], sp[1], zs)
            other_params["X"] = sp[0]
            other_params["Y"] = sp[1]
            other_params["Z"] = zs
            if self.is_arc:
                other.start_angle = self.end_angle
                other.end_angle = self.start_angle
                other_name = "G2" if other_name in _CMD_MOVE_CCW else "G3"
                cx, cy = self.center_xy
                other_params["I"] = cx - ep[0]
                other_params["J"] = cy - ep[1]
            else:
                other.start_angle = 0.0
                other.end_angle = 0.0
        else:
            other.start_point = (sp[0], sp[1], zs)
            other.end_point = (ep[0], ep[1], ze)
            other_params["Z"] = ze
            other.start_angle = self.start_angle
            other.end_angle = self.end_angle

        other.cmd_name = other_name
        other.params = other_params
        return other

    def split(self, split_length):
        """Splits the edge into two parts, the first `split_length` long."""
        split_length = min(split_length, self.xy_length)
        p = split_length / self.xy_length
        one_minus_p = 1.0 - p
        first_params = self.params.copy()
        second_params = self.params.copy()

        sp = self.start_point
        ep = self.end_point

        if self.is_line:
            split_point = (
                sp[0] * one_minus_p + ep[0] * p,
                sp[1] * one_minus_p + ep[1] * p,
                sp[2] * one_minus_p + ep[2] * p,
            )
        elif self.is_arc:
            angle = self.start_angle * one_minus_p + self.end_angle * p
            cx, cy = self.center_xy
            sx = cx + self.radius * math.cos(angle)
            sy = cy + self.radius * math.sin(angle)
            split_point = (sx, sy, sp[2] * one_minus_p + ep[2] * p)
            second_params["I"] = cx - sx
            second_params["J"] = cy - sy
        else:
            raise Exception("Invalid type, can only split (non-rapid) lines and arcs")

        first_params["X"] = split_point[0]
        first_params["Y"] = split_point[1]
        first_params["Z"] = split_point[2]

        first = AnnotatedGCode(self.cmd_name, first_params, self.annotations, sp)
        second = AnnotatedGCode(self.cmd_name, second_params, self.annotations, split_point)
        return first, second