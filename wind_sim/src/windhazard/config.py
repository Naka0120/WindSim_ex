"""Configuration loading (YAML + ``extends`` inheritance) and validation.

Region configs inherit from ``default.yaml`` via ``extends:`` and override only
what differs. Unknown keys are rejected so that typos cannot silently fall back
to defaults. Values given as ``"auto"`` must be resolved by
:func:`resolve_auto` before a simulation is built; unresolved values raise
:class:`ConfigError` instead of being guessed.
"""

from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path
from typing import Any, Literal

import yaml
from pydantic import BaseModel, ConfigDict, Field, ValidationError, field_validator, model_validator

AUTO = "auto"
# geometry.source_type values whose buildings are read from data_sources.buildings.local_dir
FILE_SOURCES = ("PLATEAU",)


class ConfigError(ValueError):
    """Raised for invalid or unresolved configuration."""


class _Strict(BaseModel):
    model_config = ConfigDict(extra="forbid")


# --------------------------------------------------------------------------- target
class TargetArea(_Strict):
    """Evaluation area. ``center_rect``: rectangle around a centre with independent
    east-west / north-south widths (aligned with projected grid north)."""

    type: Literal["bbox_local", "geojson", "center_rect"]
    xmin: float | None = None
    xmax: float | None = None
    ymin: float | None = None
    ymax: float | None = None
    path: str | None = None
    center_lat: float | None = Field(default=None, ge=-90, le=90)   # default: target.center_lat
    center_lon: float | None = Field(default=None, ge=-180, le=180)
    width_ew_m: float | None = Field(default=None, gt=0)
    width_ns_m: float | None = Field(default=None, gt=0)

    @model_validator(mode="after")
    def _check(self) -> "TargetArea":
        if self.type == "bbox_local":
            vals = (self.xmin, self.xmax, self.ymin, self.ymax)
            if any(v is None for v in vals):
                raise ValueError("bbox_local requires xmin, xmax, ymin, ymax")
            if not (self.xmin < self.xmax and self.ymin < self.ymax):  # type: ignore[operator]
                raise ValueError("bbox_local requires xmin<xmax and ymin<ymax")
        elif self.type == "center_rect":
            if self.width_ew_m is None or self.width_ns_m is None:
                raise ValueError("center_rect requires width_ew_m and width_ns_m")
        elif self.path is None:
            raise ValueError("geojson target_area requires path")
        return self


class LatLon(_Strict):
    lat: float = Field(ge=-90, le=90)
    lon: float = Field(ge=-180, le=180)


class TargetConfig(_Strict):
    region_name: str | None = None
    center_lat: float | None = Field(default=None, ge=-90, le=90)
    center_lon: float | None = Field(default=None, ge=-180, le=180)
    target_area: TargetArea | None = None
    # the evaluation area must be confirmed by the user (e.g. on a map) before CFD
    target_area_confirmed: bool = False
    # input-data extent = evaluation area + this margin [m] (distinct from the CFD domain)
    data_extent_buffer_m: float = Field(default=0.0, ge=0)
    crs: str = AUTO
    model_origin: LatLon | None = None


# --------------------------------------------------------------------------- geometry
class BoxBuilding(_Strict):
    type: Literal["box"]
    name: str
    center: tuple[float, float]
    size: tuple[float, float, float]  # (Lx, Ly, H) [m]
    rotation_deg: float = 0.0
    base_elevation: float = 0.0

    @field_validator("size")
    @classmethod
    def _positive(cls, v: tuple[float, float, float]) -> tuple[float, float, float]:
        if any(s <= 0 for s in v):
            raise ValueError("box size must be positive")
        return v


class CityGMLOptions(_Strict):
    """Reading/standardising CityGML LOD1 buildings (PLATEAU)."""

    # buildings whose footprint intersects this area are kept (whole building, not clipped)
    clip_to: Literal["data_extent"] = "data_extent"
    # footprint simplification tolerance [m] (0 = none). Removes vertices that are finer than
    # the CFD mesh can resolve; the change in footprint area is reported.
    simplify_tolerance_m: float = Field(default=0.0, ge=0)
    # buildings below these limits are excluded and counted in the report (0 = keep all)
    min_footprint_area_m2: float = Field(default=0.0, ge=0)
    min_height_m: float = Field(default=0.0, ge=0)


class GeometryConfig(_Strict):
    source_type: str | None = None
    citygml: CityGMLOptions = Field(default_factory=CityGMLOptions)
    length_unit: Literal["m"] = "m"
    vertical_datum: str | None = None
    terrain: Literal["flat"] = "flat"
    buildings: list[BoxBuilding] = Field(default_factory=list)
    missing_geometry_policy: Literal["report", "error"] = "report"
    max_building_height: float = 400.0
    # True only for verification runs without buildings (e.g. ABL horizontal
    # homogeneity check); requires domain.reference_height
    allow_empty: bool = False
    building_lod: int | None = None
    building_source: str | None = None


# --------------------------------------------------------------------------- physics
class WindConfig(_Strict):
    reference_wind_speed: float = Field(gt=0)
    reference_height: float = Field(gt=0)
    wind_directions: list[float]
    inlet_velocity_profile: Literal["logarithmic"] = "logarithmic"
    roughness_length: float | Literal["auto"] = AUTO
    displacement_height: float | Literal["auto"] = AUTO

    @field_validator("wind_directions")
    @classmethod
    def _dirs(cls, v: list[float]) -> list[float]:
        if not v:
            raise ValueError("wind_directions must not be empty")
        if any(not (0 <= d < 360) for d in v):
            raise ValueError("wind directions must be in [0, 360)")
        return v


class AtmosphereConfig(_Strict):
    atmospheric_stability: Literal["neutral"] = "neutral"
    kinematic_viscosity: float = Field(default=1.5e-5, gt=0)


class TurbulenceConfig(_Strict):
    model: Literal["kEpsilon"] = "kEpsilon"
    kappa: float = 0.41
    Cmu: float = 0.09
    C1: float = 1.44
    C2: float = 1.92
    # "default": model default (1.3). "abl_consistent": kappa^2 / ((C2 - C1) sqrt(Cmu)),
    # which makes the Richards & Hoxey log profile an exact solution of k-epsilon.
    sigma_epsilon: float | Literal["default", "abl_consistent"] = "default"
    # "standard": OpenFOAM epsilonWallFunction (uses kappa*y, ignores z0).
    # "atm_rough": project library epsilonAtmRoughWallFunction (kappa*(y+z0)),
    # consistent with nutkAtmRoughWallFunction (openfoam/src/windhazardWallFunctions).
    epsilon_wall_function: Literal["standard", "atm_rough"] = "standard"
    # OpenFOAM Foundation RAS models bound epsilon so that nut <= nutMaxCoeff * nu
    # (default 1e5 -> 1.5 m2/s for air). An ABL needs nut = kappa u* (z - d + z0),
    # i.e. O(10-100) m2/s, so the default clips nut aloft and destroys k.
    nut_max_coeff: float = Field(default=1e8, gt=0)

    def sigma_epsilon_value(self) -> float | None:
        if self.sigma_epsilon == "default":
            return None
        if self.sigma_epsilon == "abl_consistent":
            return self.kappa**2 / ((self.C2 - self.C1) * self.Cmu**0.5)
        return float(self.sigma_epsilon)


class DomainConfig(_Strict):
    upstream_H: float = Field(default=5.0, gt=0)
    downstream_H: float = Field(default=15.0, gt=0)
    lateral_H: float = Field(default=5.0, gt=0)
    top_H: float = Field(default=5.0, gt=0)
    max_blockage_ratio: float = 0.03
    reference_height: float | None = Field(default=None, gt=0)  # H when there are no buildings
    # "slip": no shear at the top. "abl_fixed": U, k, epsilon fixed to the inflow ABL
    # profile values at the top height (supplies the momentum lost to ground friction).
    top_boundary: Literal["slip", "abl_fixed"] = "slip"


class RefinementBox(_Strict):
    name: str
    min: tuple[float, float, float]
    max: tuple[float, float, float]
    level: int = Field(ge=0)


class AreaRefinement(_Strict):
    """Refinement over a named area (local frame), converted per wind direction to the
    axis-aligned bounding box of the rotated area in the CFD frame."""

    name: str
    area: Literal["evaluation_area", "data_extent"]
    margin_m: float = Field(default=0.0, ge=0)
    z_max: float = Field(gt=0)       # [m] above ground
    level: int = Field(ge=0)


class GapRefinement(_Strict):
    """Refine the mesh inside narrow gaps between buildings (gap < max_gap_m), up to the
    lower roof of the pair plus height_margin_m. Building shapes are not modified."""

    max_gap_m: float = Field(gt=0)
    level: int = Field(ge=0)
    margin_m: float = Field(default=2.0, ge=0)          # horizontal growth of each gap region
    height_margin_m: float = Field(default=4.0, ge=0)


class NotchRefinement(_Strict):
    """Refine narrow re-entrant notches of a single building's footprint (openings
    narrower than max_width_m), detected as the morphological closing of the footprint by
    a disc of diameter max_width_m minus the footprints. Building shapes are not modified.
    The region is grown by margin_m (also beyond the notch mouth, to connect smoothly to
    the surrounding mesh) and extends from below ground to the building roof +
    height_margin_m. Regions at the same level as mesh.gap_refinement are merged with the
    gap regions (one refinement surface, no double processing)."""

    enabled: bool = True
    max_width_m: float = Field(default=8.0, gt=0)
    level: int = Field(default=4, ge=0)
    margin_m: float = Field(default=4.0, ge=0)
    height_margin_m: float = Field(default=4.0, ge=0)
    min_area_m2: float = Field(default=4.0, ge=0)   # ignore slivers from polygon noise


class MeshConfig(_Strict):
    @model_validator(mode="before")
    @classmethod
    def _removed_keys(cls, data: Any) -> Any:
        # removed 2026-12-07: it was never implemented (no effect). Refuse it explicitly so an old
        # config does not silently lose a refinement it seemed to request.
        if isinstance(data, dict) and "pedestrian_refinement" in data:
            raise ValueError("mesh.pedestrian_refinement was removed (it was never implemented and had no "
                             "effect); refine near the ground with mesh.area_refinements "
                             "{name, area, margin_m, z_max, level} or mesh.refinement_boxes instead")
        return data

    base_cell_size: float = Field(gt=0)
    first_cell_height: float = Field(gt=0)
    vertical_cells: int = Field(ge=4)
    building_level: tuple[int, int] = (2, 2)
    refinement_boxes: list[RefinementBox] = Field(default_factory=list)
    area_refinements: list[AreaRefinement] = Field(default_factory=list)
    gap_refinement: GapRefinement | None = None
    notch_refinement: NotchRefinement | None = None
    max_cells: int = Field(gt=0)
    # safety margin on the a-priori cell estimate (cfd/cell_estimate.py). The resource checks
    # (max_cells, disk, memory before meshing) use estimate x (1 + margin) so that a model error
    # cannot lead to an underestimate; set from the validation of the estimator on meshed cases
    # (docs/development_plan.md), not fitted to one region.
    cell_estimate_margin: float = Field(default=0.15, ge=0.0)
    n_cells_between_levels: int = 3
    # snappyHexMesh meshQualityControls max{Internal,Boundary}Skewness. OpenFOAM's usual
    # boundary value is 20, but checkMesh flags any face above 4, so snapping is held below
    # that limit: where snapping would exceed it, snappy leaves the face unsnapped instead.
    # snappy and checkMesh evaluate skewness slightly differently (USJ: a face accepted by
    # snappy at 4 was 4.30 in checkMesh), hence the margin below 4.
    max_skewness: float = Field(default=3.5, gt=0)


class ConvergenceConfig(_Strict):
    residuals: dict[str, float]
    probe_window: int = 200
    probe_rel_tolerance: float = 0.01
    max_continuity_error: float = 1e-3
    # Fields whose residual may stall at a constant value (e.g. epsilon with wall
    # functions). They pass only if the residual is flat over probe_window AND the
    # field's own probe values are stationary; reported as "plateau_stationary".
    plateau_fields: list[str] = Field(default_factory=list)
    plateau_rel_tolerance: float = 1e-3


class AveragingConfig(_Strict):
    """Iteration averaging for steady RANS runs that oscillate (e.g. wake shedding).

    Phase 1 runs ``spinup_iterations`` without averaging; phase 2 restarts and
    accumulates UMean / UPrime2Mean over ``average_iterations``. The result is an
    average over pseudo-time (SIMPLE iterations), NOT a physical time average.
    """

    enabled: bool = False
    spinup_iterations: int = Field(default=1000, gt=0)
    average_iterations: int = Field(default=2000, gt=0)
    mean_rel_tolerance: float = 0.02   # |mean(1st half) - mean(2nd half)| / mean at monitors


class SolverConfig(_Strict):
    name: Literal["simpleFoam"] = "simpleFoam"
    simulation_type: Literal["steady_RANS"] = "steady_RANS"
    max_iterations: int = Field(gt=0)
    write_interval: int = Field(gt=0)
    convergence: ConvergenceConfig
    relaxation: dict[str, float] = Field(
        default_factory=lambda: {"p": 0.3, "U": 0.7, "k": 0.5, "epsilon": 0.5})
    averaging: AveragingConfig = Field(default_factory=AveragingConfig)
    # OpenFOAM's own residualControl stop = convergence.residuals x this factor
    # (null: no early stop, run to max_iterations). Tighter than the acceptance
    # thresholds so that slow monitor-point convergence can finish (2026-11-25).
    residual_control_factor: float | None = Field(default=0.1, gt=0)
    # Divergence watchdog (numerical blow-up detection only; not a convergence criterion and
    # not a hazard class). The run is stopped when the maximum |U| anywhere in the domain
    # exceeds this factor x the inflow speed at the domain top (the largest inflow speed).
    # Nothing is clipped: the solver is only stopped. (2026-12-01)
    divergence_max_speed_factor: float = Field(default=3.0, gt=1)
    # The max-|U| check starts this many iterations after the solver starts: the start-up
    # transient from the uniform initial field reaches up to 136 m/s (USJ, iterations 2-6)
    # and falls below 45 m/s after iteration 34. NaN/continuity checks are always active.
    divergence_speed_check_after: int = Field(default=50, ge=0)

    @field_validator("relaxation")
    @classmethod
    def _relax(cls, v: dict[str, float]) -> dict[str, float]:
        missing = {"p", "U", "k", "epsilon"} - set(v)
        if missing:
            raise ValueError(f"relaxation missing {sorted(missing)}")
        if any(not (0 < x <= 1) for x in v.values()):
            raise ValueError("relaxation factors must be in (0, 1]")
        return v


class OpenFOAMConfig(_Strict):
    runner: Literal["multipass", "local"] = "multipass"
    instance: str = "openfoam"
    bashrc: str = AUTO
    remote_workdir: str = "/home/ubuntu/windhazard_cases"
    n_procs: int = Field(default=1, ge=1)
    write_format: Literal["binary", "ascii"] = "binary"
    retrieve_fields: bool = True


class OutputConfig(_Strict):
    evaluation_height: float = Field(default=1.5, gt=0)
    wind_metric: Literal["mean_wind_speed"] = "mean_wind_speed"
    direction_aggregation: Literal["maximum"] = "maximum"
    map_resolution: float = Field(default=1.0, gt=0)
    output_crs: str = AUTO
    output_formats: list[Literal["GeoTIFF", "PNG", "CSV"]]
    building_mask: bool = True
    colormap: str = "viridis"
    vmax: float | None = None
    # iteration averaging: grid points with sigma_V above this are flagged
    # "unsteady / low confidence" (hatched in PNG, flag column/band in CSV/GeoTIFF)
    unsteady_sigma_threshold: float = Field(default=0.5, gt=0)
    # appended to output file names (maps, fields, report copy), e.g. a sensitivity variant;
    # outputs of a different configuration are never overwritten (pipeline refuses)
    label_suffix: str | None = Field(default=None, pattern=r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")


class MonitoringCategories(_Strict):
    """Which kinds of monitor points to place (cfd/monitoring.py)."""
    narrow_spaces: bool = True    # gaps between buildings and notches narrower than narrow_space_max_width_m
    corners: bool = True          # lateral (separation) corners of the tallest buildings
    wakes: bool = True            # downstream of the tallest buildings
    open: bool = True             # reference points far from buildings (stable area)
    high_speed: bool = True       # local maxima of |U| in a preliminary result (needs preliminary_result)
    high_sigma: bool = True       # largest iteration std in a preliminary result (needs sigma column)


class MonitoringConfig(_Strict):
    """Automatic monitor points (probes written every iteration). Recording only: the
    convergence criteria do not use them unless use_for_convergence (not implemented, must
    stay false; changing the criteria needs the user's approval)."""
    enabled: bool = False
    categories: MonitoringCategories = Field(default_factory=MonitoringCategories)
    max_points: int = Field(default=150, ge=1)               # total, all heights (after fluid check)
    # extra candidates planned beyond max_points, replacing points the mesh check drops
    reserve_fraction: float = Field(default=0.3, ge=0)
    max_points_per_category: int = Field(default=40, ge=1)   # locations per category
    # no category gets more than this share of the planned points (narrow spaces have several
    # heights per location and would otherwise take most of the budget)
    max_category_share: float = Field(default=0.4, gt=0, le=1)
    min_spacing_m: float = Field(default=10.0, ge=0)         # horizontal, between points of one height
    heights_m: list[float] = Field(default_factory=list)     # extra heights above ground (eval height always)
    narrow_space_max_width_m: float = Field(default=8.0, gt=0)
    narrow_space_min_area_m2: float = Field(default=4.0, ge=0)
    # narrow spaces are also monitored at these fractions of the building height (blow-ups
    # start in the upper part of tall notches, USJ 2026-12-01)
    narrow_space_height_fractions: list[float] = Field(default_factory=lambda: [0.5, 0.9])
    n_tallest_buildings: int = Field(default=10, ge=0)
    corner_offset_m: float = Field(default=4.0, gt=0)
    wake_distances_H: list[float] = Field(default_factory=lambda: [1.0, 3.0])
    n_open: int = Field(default=3, ge=0)
    # outside the evaluation area: only buildings at least this tall (narrow spaces, corners)
    outside_evaluation_area: bool = True
    outside_min_building_height_m: float = Field(default=30.0, ge=0)
    max_points_outside: int = Field(default=40, ge=0)
    # preliminary result for high_speed / high_sigma: a map CSV written by this system
    # (columns x_local_m, y_local_m, V_m_s or V_iter_mean_m_s [, sigma_V_iter_m_s])
    preliminary_result: str | None = None
    n_high_speed: int = Field(default=20, ge=0)
    n_high_sigma: int = Field(default=20, ge=0)
    result_peak_radius_m: float = Field(default=20.0, gt=0)  # high_speed/high_sigma: local maxima within
    fields: list[str] = Field(default_factory=lambda: ["U", "p", "k", "epsilon"])
    use_for_convergence: bool = False

    @field_validator("use_for_convergence")
    @classmethod
    def _no_convergence_use(cls, v: bool) -> bool:
        if v:
            raise ValueError("monitoring.use_for_convergence=true is not implemented: the convergence "
                             "criteria are unchanged (changing them needs the user's approval)")
        return v

    @field_validator("narrow_space_height_fractions")
    @classmethod
    def _fractions(cls, v: list[float]) -> list[float]:
        if any(not 0 < f < 1 for f in v):
            raise ValueError("narrow_space_height_fractions must be in (0, 1)")
        return v


class ArchiveConfig(_Strict):
    target_dir: str = "outputs/archive/vm_cases"   # host directory (relative to the repository)
    compress: Literal["zstd", "gzip"] = "zstd"
    # never deletes by itself: deleting also needs `windhazard archive --delete` and a typed confirmation
    delete_after_verify: bool = False


class StorageConfig(_Strict):
    """What is written and kept on the VM and the host. Field write interval =
    solver.write_interval (single source)."""
    keep_latest: int = Field(default=1, ge=1)              # purgeWrite: latest field writes kept
    keep_iterations: list[int] = Field(default_factory=list)  # also kept (hard-linked to keep/<it>)
    # evaluation-plane snapshots every N iterations (None = off). 20 rather than 50 to reduce
    # aliasing of iteration oscillations whose period divides N (sigma underestimated); it does
    # not remove aliasing completely. Monitor points are recorded every iteration regardless.
    plane_snapshot_interval: int | None = Field(default=20, gt=0)
    # first iteration of the evaluation-plane snapshots (None = from the start of the run, as
    # before). E.g. 2001 with interval 20 saves 2020, 2040, ... only (the averaging window).
    # Residuals, monitor points, divergence and resource monitoring are not affected.
    plane_snapshot_start: int | None = Field(default=None, ge=0)
    # after a parallel run the kept iterations and the latest time are reconstructed; the
    # decomposed data (processor*) is deleted unless this is true (needed to restart in parallel)
    keep_decomposed: bool = False
    min_free_disk_gb_vm: float = Field(default=2.0, ge=0)
    min_free_disk_gb_host: float = Field(default=5.0, ge=0)
    disk_check_interval_s: float = Field(default=60.0, gt=0)
    # VM memory is sampled at every watchdog tick (~10 s) and logged to logs/resources.<step>.csv;
    # the run is stopped when available memory + free swap falls below this (before an OOM kill)
    min_free_memory_mb: float = Field(default=100.0, ge=0)
    archive: ArchiveConfig = Field(default_factory=ArchiveConfig)


class Config(_Strict):
    target: TargetConfig
    geometry: GeometryConfig
    wind: WindConfig
    atmosphere: AtmosphereConfig
    turbulence: TurbulenceConfig
    domain: DomainConfig
    mesh: MeshConfig
    solver: SolverConfig
    openfoam: OpenFOAMConfig
    output: OutputConfig
    monitoring: MonitoringConfig = Field(default_factory=MonitoringConfig)
    storage: StorageConfig = Field(default_factory=StorageConfig)
    data_sources: dict[str, Any] | None = None

    # populated by load_config, excluded from schema checks
    source_files: list[str] = Field(default_factory=list)

    @model_validator(mode="after")
    def _storage_consistent(self) -> "Config":
        wi = self.solver.write_interval
        if self.solver.averaging.enabled and self.storage.keep_iterations:
            raise ValueError("storage.keep_iterations is not supported with solver.averaging "
                             "(the averaging phases set their own write times)")
        bad = [it for it in self.storage.keep_iterations if it <= 0 or it % wi]
        if bad:
            raise ValueError(f"storage.keep_iterations {bad} must be positive multiples of "
                             f"solver.write_interval={wi} (fields are only written there)")
        return self


# --------------------------------------------------------------------------- loading
def deep_merge(base: dict[str, Any], override: dict[str, Any]) -> dict[str, Any]:
    """Recursively merge ``override`` into a copy of ``base``. Lists are replaced, not merged."""
    out = copy.deepcopy(base)
    for key, val in override.items():
        if isinstance(val, dict) and isinstance(out.get(key), dict):
            out[key] = deep_merge(out[key], val)
        else:
            out[key] = copy.deepcopy(val)
    return out


def _load_raw(path: Path, _chain: tuple[Path, ...] = ()) -> tuple[dict[str, Any], list[str]]:
    path = path.resolve()
    if path in _chain:
        raise ConfigError(f"circular 'extends' chain: {' -> '.join(map(str, _chain + (path,)))}")
    if not path.is_file():
        raise ConfigError(f"config file not found: {path}")
    data = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    if not isinstance(data, dict):
        raise ConfigError(f"top level of {path} must be a mapping")
    parent = data.pop("extends", None)
    if parent is None:
        return data, [str(path)]
    base, files = _load_raw(path.parent / parent, _chain + (path,))
    return deep_merge(base, data), files + [str(path)]


def load_config(path: str | Path) -> Config:
    raw, files = _load_raw(Path(path))
    try:
        cfg = Config.model_validate(raw)
    except ValidationError as exc:
        raise ConfigError(f"invalid configuration ({path}):\n{exc}") from exc
    cfg.source_files = files
    return cfg


def config_hash(cfg: Config) -> str:
    payload = json.dumps(cfg.model_dump(mode="json", exclude={"source_files"}), sort_keys=True)
    return hashlib.sha256(payload.encode()).hexdigest()[:16]


def resolve_auto(cfg: Config) -> list[str]:
    """Check that every value needed for a CFD run is resolved.

    Returns a list of warnings; raises :class:`ConfigError` listing every
    unresolved item. Automatic estimation of z0/d from land use is not
    implemented yet, so ``auto`` there is an error rather than a silent default.
    """
    errors: list[str] = []
    warnings: list[str] = []
    if cfg.wind.roughness_length == AUTO:
        errors.append("wind.roughness_length is 'auto' but automatic z0 estimation is not implemented; set a value")
    if cfg.wind.displacement_height == AUTO:
        errors.append("wind.displacement_height is 'auto' but automatic d estimation is not implemented; set a value")
    if cfg.target.target_area is None:
        errors.append("target.target_area must be defined (evaluation area cannot be inferred from a name)")
    elif not cfg.target.target_area_confirmed:
        errors.append("target.target_area_confirmed is false: check the evaluation area on a map "
                      "(`windhazard region`) and set it to true before running CFD")
    file_based = cfg.geometry.source_type in FILE_SOURCES
    if file_based:
        src = (cfg.data_sources or {}).get("buildings") or {}
        if not src.get("local_dir"):
            errors.append("data_sources.buildings.local_dir is required for file-based geometry")
        if cfg.geometry.buildings:
            errors.append("geometry.buildings must be empty when buildings are read from files")
    elif not cfg.geometry.buildings:
        if not cfg.geometry.allow_empty:
            errors.append("geometry.buildings is empty: no geometry to simulate")
        elif cfg.domain.reference_height is None:
            errors.append("empty domain requires domain.reference_height")
        else:
            warnings.append("no buildings: empty-domain verification run")
    has_origin = cfg.target.model_origin is not None or (
        cfg.target.center_lat is not None and cfg.target.center_lon is not None
    )
    if not has_origin and "GeoTIFF" in cfg.output.output_formats:
        errors.append("GeoTIFF output needs target.model_origin or center_lat/center_lon")
    for k in ("p", "U", "k", "epsilon"):
        if k not in cfg.solver.convergence.residuals:
            errors.append(f"solver.convergence.residuals missing '{k}'")
    if errors:
        raise ConfigError("unresolved configuration:\n  - " + "\n  - ".join(errors))
    return warnings
