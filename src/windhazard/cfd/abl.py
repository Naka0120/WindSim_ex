"""Wind direction conventions and neutral atmospheric boundary layer (ABL) profiles.

Coordinate convention (local model frame): x = grid east, y = grid north, z = up.
Meteorological wind direction theta is the direction the wind blows *from*,
clockwise from north (N=0, E=90, S=180, W=270). The flow (travel) vector is

    flow = (-sin theta, -cos theta, 0)

so a west wind (270) travels toward +x.

CFD frame: the geometry is rotated about the z axis so that the flow is
always +x in the OpenFOAM case (inlet at x_min). ``local_to_cfd_angle``
returns that rotation.

ABL profiles follow Richards & Hoxey (1993) with displacement height d:

    u*  = kappa * Uref / ln((Zref - d + z0) / z0)
    U(z)   = u*/kappa * ln((z - d + z0) / z0)
    k      = u*^2 / sqrt(Cmu)
    eps(z) = u*^3 / (kappa * (z - d + z0))
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np


class ABLError(ValueError):
    """Raised when ABL parameters are physically inconsistent."""


def flow_vector(met_direction_deg: float) -> tuple[float, float]:
    """Unit horizontal flow vector (x=east, y=north) for a meteorological direction."""
    th = math.radians(met_direction_deg)
    fx, fy = -math.sin(th), -math.cos(th)
    # clean tiny floating noise so 270 deg gives exactly (1, 0)
    return (0.0 if abs(fx) < 1e-12 else fx, 0.0 if abs(fy) < 1e-12 else fy)


def local_to_cfd_angle(met_direction_deg: float) -> float:
    """Rotation angle phi [rad] (counter-clockwise) mapping local coords to CFD coords.

    Applying R(phi) to the flow vector yields (1, 0).
    """
    fx, fy = flow_vector(met_direction_deg)
    return -math.atan2(fy, fx)


def rotate_xy(x: np.ndarray, y: np.ndarray, phi: float) -> tuple[np.ndarray, np.ndarray]:
    c, s = math.cos(phi), math.sin(phi)
    return c * x - s * y, s * x + c * y


def direction_label(met_direction_deg: float) -> str:
    labels = ["N", "NNE", "NE", "ENE", "E", "ESE", "SE", "SSE",
              "S", "SSW", "SW", "WSW", "W", "WNW", "NW", "NNW"]
    return labels[int(round(met_direction_deg / 22.5)) % 16]


@dataclass(frozen=True)
class ABLProfile:
    u_ref: float
    z_ref: float
    z0: float
    d: float = 0.0
    kappa: float = 0.41
    cmu: float = 0.09

    def __post_init__(self) -> None:
        if self.z0 <= 0:
            raise ABLError(f"z0 must be > 0 (got {self.z0})")
        if self.d < 0:
            raise ABLError(f"d must be >= 0 (got {self.d})")
        if self.z_ref - self.d <= 10 * self.z0:
            raise ABLError(
                f"reference height Zref={self.z_ref} m is too close to d+z0 "
                f"(d={self.d}, z0={self.z0}); the log law is not valid there. "
                "Revise reference_height or roughness parameters."
            )

    @property
    def u_star(self) -> float:
        return self.kappa * self.u_ref / math.log((self.z_ref - self.d + self.z0) / self.z0)

    @property
    def k(self) -> float:
        return self.u_star**2 / math.sqrt(self.cmu)

    def velocity(self, z: np.ndarray | float) -> np.ndarray:
        z = np.asarray(z, dtype=float)
        zz = np.maximum(z - self.d, 0.0)
        return self.u_star / self.kappa * np.log((zz + self.z0) / self.z0)

    def epsilon(self, z: np.ndarray | float) -> np.ndarray:
        z = np.asarray(z, dtype=float)
        zz = np.maximum(z - self.d, 0.0)
        return self.u_star**3 / (self.kappa * (zz + self.z0))

    def summary(self) -> dict[str, float]:
        return {
            "Uref": self.u_ref, "Zref": self.z_ref, "z0": self.z0, "d": self.d,
            "kappa": self.kappa, "Cmu": self.cmu, "u_star": self.u_star, "k": self.k,
            "epsilon_at_Zref": float(self.epsilon(self.z_ref)),
        }

    def consistency_warnings(self, first_cell_center: float, evaluation_height: float) -> list[str]:
        """Checks of the mesh / evaluation setup against the profile."""
        w: list[str] = []
        if first_cell_center <= self.z0:
            w.append(
                f"first ground cell centre ({first_cell_center:.3f} m) <= z0 ({self.z0} m): "
                "rough wall function is outside its validity range"
            )
        if evaluation_height <= self.d + self.z0:
            w.append(
                f"evaluation height {evaluation_height} m is within d+z0={self.d + self.z0} m: "
                "inlet log profile is undefined there"
            )
        if self.d > 0:
            w.append(
                "d > 0: inflow below z=d is clipped to zero velocity; confirm this is intended "
                "for an explicitly modelled urban area"
            )
        return w
