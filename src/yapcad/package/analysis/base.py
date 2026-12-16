"""Shared data structures for analysis/validation plans."""

from __future__ import annotations

import abc
from dataclasses import dataclass, field
from pathlib import Path
from typing import (
    Any, Callable, Dict, Iterable, List, Optional, Sequence, Type,
)


@dataclass
class ExecutionConfig:
    """Execution context for an analysis plan."""

    mode: str = "local"
    command: Optional[str] = None
    transport: Optional[str] = None
    host: Optional[str] = None
    workdir: Optional[str] = None
    env: Dict[str, str] = field(default_factory=dict)
    options: Dict[str, Any] = field(default_factory=dict)
    license: Dict[str, Any] = field(default_factory=dict)

    @property
    def is_remote(self) -> bool:
        return self.mode.lower() in {"remote", "batch"}


@dataclass
class AnalysisPlan:
    """Representation of a validation/analysis plan loaded from YAML."""

    plan_id: str
    kind: str
    backend: str
    name: Optional[str] = None
    description: Optional[str] = None
    geometry: Dict[str, Any] = field(default_factory=dict)
    materials: Dict[str, Any] = field(default_factory=dict)
    loads: List[Dict[str, Any]] = field(default_factory=list)
    boundary_conditions: List[Dict[str, Any]] = field(default_factory=list)
    acceptance: Dict[str, Any] = field(default_factory=dict)
    backend_options: Dict[str, Any] = field(default_factory=dict)
    execution: ExecutionConfig = field(default_factory=ExecutionConfig)
    attachments: List[Dict[str, Any]] = field(default_factory=list)
    metadata: Dict[str, Any] = field(default_factory=dict)
    raw: Dict[str, Any] = field(default_factory=dict)

    @property
    def normalized_backend(self) -> str:
        return self.backend.lower()


@dataclass
class AnalysisResult:
    """Container for results emitted by analysis adapters."""

    plan_id: str
    status: str
    metrics: Dict[str, Any] = field(default_factory=dict)
    summary: Dict[str, Any] = field(default_factory=dict)
    artifacts: List[Dict[str, Any]] = field(default_factory=list)
    summary_path: Optional[Path] = None
    backend: Optional[str] = None
    timestamp: Optional[str] = None
    notes: Optional[str] = None

    def to_manifest_entry(self, package_root: Path) -> Dict[str, Any]:
        entry: Dict[str, Any] = {
            "plan": self.plan_id,
            "status": self.status,
        }
        if self.backend:
            entry["backend"] = self.backend
        if self.timestamp:
            entry["timestamp"] = self.timestamp
        if self.summary_path is not None:
            try:
                entry["path"] = str(self.summary_path.relative_to(package_root))
            except ValueError:
                entry["path"] = str(self.summary_path)
        if self.metrics:
            entry["metrics"] = self.metrics
        if self.artifacts:
            entry["artifacts"] = self.artifacts
        if self.notes:
            entry["notes"] = self.notes
        if self.summary:
            entry["summary"] = self.summary
        return entry


# Comparison operators accepted in acceptance criteria.  ``==`` and ``~=``
# compare within the criterion's ``tolerance`` (default 0).
_COMPARISONS: Dict[str, Callable[[float, float, float], bool]] = {
    "<=": lambda value, limit, tol: value <= limit,
    "<": lambda value, limit, tol: value < limit,
    ">=": lambda value, limit, tol: value >= limit,
    ">": lambda value, limit, tol: value > limit,
    "==": lambda value, limit, tol: abs(value - limit) <= tol,
    "~=": lambda value, limit, tol: abs(value - limit) <= tol,
}


def _exact_name(key: str) -> Iterable[str]:
    return (key,)


def evaluate_acceptance(
    metrics: Dict[str, Any],
    acceptance: Dict[str, Any],
    *,
    candidates: Callable[[str], Iterable[str]] = _exact_name,
) -> Dict[str, Any]:
    """Evaluate ``acceptance`` criteria against ``metrics``.

    ``candidates`` maps a criterion name to the metric names to try, in
    order; by default only the exact name is tried.  A criterion that
    cannot be evaluated -- no metric of that name was produced, it has no
    ``limit``, or its ``comparison`` is unknown -- makes the status
    ``error``: nothing was measured against it, so the plan must not pass.

    Returns a mapping with ``status`` (``passed``, ``failed``, ``error``,
    or ``pending`` when there are neither criteria nor metrics),
    ``statusDetail``, ``acceptance_results`` (per criterion),
    ``failed_criteria`` and ``unevaluated_criteria``.
    """

    results: Dict[str, Dict[str, Any]] = {}
    failed: List[Dict[str, Any]] = []
    unevaluated: List[Dict[str, Any]] = []
    available = sorted(metrics)

    for key, rule in (acceptance or {}).items():
        rule = rule if isinstance(rule, dict) else {}
        comparison = rule.get("comparison", "<=")
        limit = rule.get("limit", rule.get("limit_mm"))
        entry: Dict[str, Any] = {
            "value": None,
            "limit": limit,
            "comparison": comparison,
            "passed": None,
        }
        results[key] = entry

        metric_name = next(
            (name for name in candidates(key)
             if metrics.get(name) is not None),
            None,
        )
        reason = None
        if metric_name is None:
            reason = "backend produced no metric of this name"
        else:
            entry["value"] = metrics[metric_name]
            if metric_name != key:
                entry["metric"] = metric_name
            if limit is None:
                reason = "criterion has no 'limit'"
            elif comparison not in _COMPARISONS:
                reason = f"unknown comparison '{comparison}'"
        if reason is None:
            try:
                value = float(entry["value"])
                limit = float(limit)
                tolerance = float(rule.get("tolerance", 0.0))
            except (TypeError, ValueError):
                reason = "metric value or limit is not a number"
        if reason is not None:
            entry["error"] = reason
            unevaluated.append({
                "criterion": key,
                "reason": reason,
                "available_metrics": available,
            })
            continue

        entry["limit"] = limit
        entry["passed"] = _COMPARISONS[comparison](value, limit, tolerance)
        if not entry["passed"]:
            failed.append({
                "criterion": key,
                "value": value,
                "limit": limit,
                "comparison": comparison,
            })

    if unevaluated:
        status = "error"
        names = ", ".join(
            f"'{item['criterion']}' ({item['reason']})" for item in unevaluated
        )
        detail = f"Acceptance criteria could not be evaluated: {names}. "
        detail += "Available metrics: "
        detail += ", ".join(available) if available else "none"
        if failed:
            detail += ". Also violated: "
            detail += ", ".join(f"'{item['criterion']}'" for item in failed)
    elif failed:
        status = "failed"
        detail = "Acceptance criteria violated"
    elif acceptance:
        status = "passed"
        detail = "Acceptance criteria satisfied"
    elif metrics:
        status = "passed"
        detail = "No acceptance criteria; metrics recorded"
    else:
        status = "pending"
        detail = "No acceptance criteria and no metrics"

    return {
        "status": status,
        "statusDetail": detail,
        "acceptance_results": results,
        "failed_criteria": failed,
        "unevaluated_criteria": unevaluated,
    }


def result_document(result: AnalysisResult) -> Dict[str, Any]:
    """Return ``result`` in the documented result-file format.

    This is the content of ``validation/results/<plan_id>/summary.json``
    and is what :func:`yapcad.package.analysis.schema.validate_result`
    checks.  Backend diagnostics (execution details, solver output, mesh
    statistics) stay in ``result.summary``, which is recorded in the
    manifest's ``validation.results`` entry; its ``statusDetail`` is
    carried here as ``notes``.
    """

    summary = result.summary or {}
    doc: Dict[str, Any] = {"plan_id": result.plan_id, "status": result.status}
    timestamp = result.timestamp or summary.get("timestamp")
    if timestamp:
        doc["timestamp"] = timestamp
    backend = result.backend or summary.get("backend")
    if backend:
        doc["backend"] = backend
    metrics = result.metrics or summary.get("metrics")
    if metrics:
        doc["metrics"] = metrics
    if summary.get("acceptance_results"):
        doc["acceptance_results"] = summary["acceptance_results"]
    if result.artifacts:
        doc["artifacts"] = result.artifacts
    errors = [
        f"{item['criterion']}: {item['reason']}"
        for item in summary.get("unevaluated_criteria", [])
    ]
    if summary.get("error"):
        errors.append(str(summary["error"]))
    if errors:
        doc["errors"] = errors
    notes = result.notes or summary.get("statusDetail") or summary.get("notes")
    if notes:
        doc["notes"] = notes
    return doc


class AnalysisAdapter(abc.ABC):
    """Base class for solver adapters."""

    name: str = "analysis-adapter"

    @abc.abstractmethod
    def run(self, manifest, plan: AnalysisPlan, workspace: Path, **kwargs: Any) -> AnalysisResult:
        """Execute the plan and return an ``AnalysisResult``."""


_BACKENDS: Dict[str, Type[AnalysisAdapter]] = {}


def register_backend(name: str, adapter_cls: Type[AnalysisAdapter]) -> None:
    key = name.lower()
    if not issubclass(adapter_cls, AnalysisAdapter):  # pragma: no cover - defensive
        raise TypeError("adapter_cls must inherit AnalysisAdapter")
    _BACKENDS[key] = adapter_cls


def get_backend(name: str) -> Optional[Type[AnalysisAdapter]]:
    return _BACKENDS.get(name.lower())


def available_backends() -> Sequence[str]:
    return tuple(sorted(_BACKENDS.keys()))


def _parse_execution_config(raw: Dict[str, Any]) -> ExecutionConfig:
    exec_cfg = ExecutionConfig(
        mode=str(raw.get("mode", "local")),
        command=raw.get("command"),
        transport=raw.get("transport"),
        host=raw.get("host"),
        workdir=raw.get("workdir"),
        env=dict(raw.get("env", {})),
        options=dict(raw.get("options", {})),
        license=dict(raw.get("license", {})),
    )
    return exec_cfg


def load_plan(path: Path | str) -> AnalysisPlan:
    """Load a YAML analysis plan and return the normalised ``AnalysisPlan``."""

    plan_path = Path(path)
    if not plan_path.exists():
        raise FileNotFoundError(f"analysis plan not found: {plan_path}")
    import yaml

    with plan_path.open("r", encoding="utf-8") as fp:
        data = yaml.safe_load(fp) or {}
    if not isinstance(data, dict):
        raise ValueError(f"analysis plan must be a mapping, got {type(data)!r}")

    required = {"id", "kind", "backend"}
    missing = [key for key in required if key not in data]
    if missing:
        raise ValueError(f"analysis plan missing required keys: {', '.join(missing)}")

    execution_raw = data.get("execution", {}) or {}
    execution = _parse_execution_config(execution_raw)

    # normalise keys
    loads = data.get("loads", []) or []
    boundary_conditions = data.get("boundaryConditions")
    if boundary_conditions is None:
        boundary_conditions = data.get("boundary_conditions", [])

    known_keys: Iterable[str] = {
        "id",
        "kind",
        "backend",
        "name",
        "description",
        "geometry",
        "materials",
        "loads",
        "boundaryConditions",
        "boundary_conditions",
        "acceptance",
        "backendOptions",
        "execution",
        "attachments",
    }

    metadata = {k: v for k, v in data.items() if k not in known_keys}

    plan = AnalysisPlan(
        plan_id=str(data["id"]),
        kind=str(data["kind"]),
        backend=str(data["backend"]),
        name=data.get("name"),
        description=data.get("description"),
        geometry=dict(data.get("geometry", {})),
        materials=dict(data.get("materials", {})),
        loads=list(loads),
        boundary_conditions=list(boundary_conditions or []),
        acceptance=dict(data.get("acceptance", {})),
        backend_options=dict(data.get("backendOptions", {})),
        execution=execution,
        attachments=list(data.get("attachments", []) or []),
        metadata=metadata,
        raw=data,
    )
    return plan


__all__ = [
    "AnalysisAdapter",
    "AnalysisPlan",
    "AnalysisResult",
    "ExecutionConfig",
    "available_backends",
    "evaluate_acceptance",
    "get_backend",
    "load_plan",
    "register_backend",
    "result_document",
]
