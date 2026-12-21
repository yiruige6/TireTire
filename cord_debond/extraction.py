"""Finite post-debond pull-out, in the material coordinates of the initial bar.

The reference contact length is L at the *equilibrium* with b=0, even if
displacement control skips that state. See MODEL.md for the offset inherent
in this two-stage approximation and the external-work identity.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from math import isfinite, sqrt

import numpy as np

from .layered import LayeredPullout, State


@dataclass(frozen=True)
class Withdrawal(State):
    """All points have debonded. A length withdrawn has also left contact."""

    withdrawn: float


class Extraction:
    """Monotone extension of LayeredPullout up to exit or a measured cord limit.

    force_limit in N is optional. At the first crossing, loading stops *at*
    the limit. The dynamics and residual load of a broken cord are unknown.
    """

    def __init__(self, model: LayeredPullout, *, force_limit: float | None = None):
        self.model = m = model
        self.force_limit = force_limit
        self.rupture = None
        if force_limit is not None:
            if isinstance(force_limit, bool) or not isfinite(force_limit) or force_limit <= 0:
                raise ValueError("帘线极限拉力须为正有限数，未知时请留空")
            if force_limit <= m.peak.force:
                self.rupture = self._first_crossing(force_limit)

        self.reference = ref = m.front(m.stop)
        self.line_force = g = m.P * m.residual
        self._a = 1 - m.external_c * g
        self._b = g / m.EA
        # D(x) is concave. Only the rising part is traversable. With a very
        # compliant rig even the final part can snap to the free, zero-force state.
        self.turn = min(m.L, max(0.0, self._a / self._b)) if g else m.L
        self.join_travel = max(m.fold.travel, ref.travel)
        self.end_travel = (self.rupture.travel if self.rupture is not None else
                           max(self.join_travel, self._travel(self.turn)))
        self._jump_into_tail = m.limit < m.stop and m.landing is None

    def _first_crossing(self, force):
        m = self.model
        if force <= m.onset.force:
            st = m.elastic(m.u0 * (force / m.onset.force))
        elif force == m.peak.force:
            st = m.peak
        else:
            lo, hi = 0.0, m.peak_progress
            for _ in range(55):
                x = (lo + hi) / 2
                if m.front(x).force < force:
                    lo = x
                else:
                    hi = x
            st = m.front(hi)
        return replace(st, stage="limit")

    def _travel(self, x):
        return self.reference.travel + x * (self._a - self._b * x / 2)

    def _withdraw(self, x, travel=None):
        m = self.model
        if travel is None:
            travel = self._travel(x)
        force = self.line_force * (m.L - x)
        end = travel - m.external_c * force
        tip = end if x == m.L else self.reference.start + x
        return Withdrawal(0.0, 0.0, tip, 0.0, end, force,
                          "out" if x == m.L else "withdrawal", travel, x)

    def at(self, travel, *, side="after"):
        """At a jump select either equilibrium using the unrounded travel."""
        if not isfinite(travel) or not 0 <= travel <= self.end_travel or side not in ("before", "after"):
            raise ValueError("位移须落在本次试验范围内，并选择 before 或 after")
        m = self.model
        if self.rupture is not None:
            return self.rupture if travel == self.end_travel else m.at(travel, side=side)
        if travel < self.join_travel:
            return m.at(travel, side=side)
        if travel == self.join_travel and side == "before" and self._jump_into_tail:
            return m.fold
        if travel == self.end_travel:
            if side == "before" and self.turn < m.L:
                return self._withdraw(self.turn, travel)
            return self._withdraw(m.L, travel)
        # Rationalized root on 0 <= x <= turn, also valid when h=0.
        d = travel - self.reference.travel
        x = 2 * d / (self._a + sqrt(max(0.0, self._a**2 - 2 * self._b * d)))
        return self._withdraw(min(x, self.turn), travel)

    def path(self, resolution=72):
        """Include exact onset, peak, jump pairs, first loss of contact and exit."""
        m = self.model
        states = m.path(resolution)
        if self.rupture is not None:
            return [p for p in states if p.travel < self.end_travel] + [self.rupture]
        states = [p for p in states if p.stage != "sliding"]
        first = self.at(self.join_travel)
        if self._jump_into_tail:
            states.append(first)
        else:
            # Continuous arrival from softening. Do not duplicate the point.
            states[-1] = first
        if first.withdrawn == m.L:
            return states
        for x in np.linspace(first.withdrawn, self.turn, resolution + 1)[1:]:
            states.append(self._withdraw(float(x)))
        if self.turn < m.L:
            states.append(self._withdraw(m.L, self.end_travel))
        return states

    def fields(self, point, z):
        """Axial displacement remains defined outside contact; slip is NaN there."""
        m = self.model
        if not isinstance(point, Withdrawal):
            return m.fields(point, z)
        z = np.asarray(z, float)
        if not np.all(np.isfinite(z) & (z >= 0) & (z <= m.L)):
            raise ValueError("坐标须落在初始埋入段内")
        length = m.L - point.withdrawn
        inside = (z <= length) & (length > 0)
        y = np.minimum(z, length)
        u = point.start + self._b * y * (z - y / 2)
        t = np.where(inside, m.residual, 0.0)
        return {
            "displacement": u,
            "slip": np.where(inside, u - m.c * t, np.nan),
            "layer": m.ca * t,
            "rubber": m.cm * t,
            "traction": t,
            "axial": self.line_force * y,
            "softening": np.ones_like(z),
        }

    def energy(self, point: Withdrawal):
        """mJ. Recoverable components and cumulative work since virgin loading.

        Shear energy lost when a slice leaves contact is a separate unresolved
        release. It is neither additional fracture energy nor Coulomb work.
        """
        if not isinstance(point, Withdrawal):
            raise ValueError("分项能量仅适用于整段脱粘后的有限抽出状态")
        m, g = self.model, self.line_force
        x = point.withdrawn
        length = m.L - x
        shear = 0.5 * m.P * m.c * m.residual**2
        slip0 = self.reference.start - m.c * m.residual
        interface0 = m.P * m.L * m.work_density(slip0) + g**2 * m.L**3 / (6 * m.EA)
        parts = {
            "fixture": 0.5 * m.external_c * point.force**2,
            "steel": g**2 * length**2 * (length / 3 + x) / (2 * m.EA),
            "rubber": shear * length,
            "interface_at_reference": float(interface0),
            "sliding": g * x * (m.L - x / 2),
            "edge_release": shear * x,
        }
        return {**parts, "total": sum(parts.values())}
