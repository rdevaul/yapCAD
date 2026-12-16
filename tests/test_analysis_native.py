"""Tests for the native yapCAD validation backend.

Tests geometric and measurement validation checks using yapCAD's built-in
functions without external solvers.
"""

import json
from pathlib import Path

import pytest

from yapcad.geom import point
from yapcad.geom3d import issolid, poly2surfaceXY
from yapcad.geom3d_util import extrude
from yapcad.metadata import get_solid_metadata, set_layer
from yapcad.package import create_package_from_entities
from yapcad.package.analysis import available_backends, get_backend
from yapcad.package.analysis.base import load_plan
from yapcad.package.analysis.yapcad_native import YapCADNativeAdapter


def _make_test_solid():
    """Create a simple test solid (100x100x10 box)."""
    poly = [
        point(0, 0),
        point(100, 0),
        point(100, 100),
        point(0, 100),
        point(0, 0),
    ]
    surf, _ = poly2surfaceXY(poly)
    sld = extrude(surf, distance=10.0)
    set_layer(get_solid_metadata(sld, create=True), "test")
    return sld


def _create_test_package(tmp_path: Path, solid):
    """Create a test package with the given solid."""
    pkg_root = tmp_path / "test.ycpkg"
    manifest = create_package_from_entities(
        [solid],
        pkg_root,
        name="Test Package",
        version="0.1.0",
    )
    manifest.save()
    return pkg_root, manifest


class TestYapCADNativeBackend:
    """Tests for the native yapCAD validation backend."""

    def test_backend_registered(self):
        """Test that yapcad backend is registered."""
        backends = available_backends()
        assert "yapcad" in backends
        assert "yapcad-native" in backends

    def test_get_backend(self):
        """Test getting the backend by name."""
        adapter_cls = get_backend("yapcad")
        assert adapter_cls is YapCADNativeAdapter

    def test_volume_check_passes(self, tmp_path: Path):
        """Test volume check that should pass."""
        solid = _make_test_solid()
        pkg_root, manifest = _create_test_package(tmp_path, solid)

        # Create validation plan
        plan_dir = pkg_root / "validation" / "plans"
        plan_dir.mkdir(parents=True, exist_ok=True)
        plan_path = plan_dir / "volume-check.yaml"
        plan_path.write_text(
            """
id: volume-check
kind: geometric
backend: yapcad
check:
  property: volume
  units: mm3
acceptance:
  volume:
    limit: 50000.0
    comparison: ">="
    description: "Minimum volume requirement"
""",
            encoding="utf-8",
        )

        plan = load_plan(plan_path)
        adapter = YapCADNativeAdapter()
        workspace = pkg_root / "validation" / "results" / plan.plan_id
        result = adapter.run(manifest, plan, workspace)

        assert result.status == "passed"
        assert "volume" in result.metrics
        # 100 x 100 x 10 = 100000 mm^3
        assert result.metrics["volume"] == pytest.approx(100000.0, rel=0.01)

    def test_volume_check_fails(self, tmp_path: Path):
        """Test volume check that should fail."""
        solid = _make_test_solid()
        pkg_root, manifest = _create_test_package(tmp_path, solid)

        plan_dir = pkg_root / "validation" / "plans"
        plan_dir.mkdir(parents=True, exist_ok=True)
        plan_path = plan_dir / "volume-check.yaml"
        plan_path.write_text(
            """
id: volume-check-fail
kind: geometric
backend: yapcad
check:
  property: volume
  units: mm3
acceptance:
  volume:
    limit: 200000.0
    comparison: ">="
    description: "Volume too high"
""",
            encoding="utf-8",
        )

        plan = load_plan(plan_path)
        adapter = YapCADNativeAdapter()
        workspace = pkg_root / "validation" / "results" / plan.plan_id
        result = adapter.run(manifest, plan, workspace)

        assert result.status == "failed"
        assert result.summary.get("failed_criteria")

    def test_bbox_check(self, tmp_path: Path):
        """Test bounding box check."""
        solid = _make_test_solid()
        pkg_root, manifest = _create_test_package(tmp_path, solid)

        plan_dir = pkg_root / "validation" / "plans"
        plan_dir.mkdir(parents=True, exist_ok=True)
        plan_path = plan_dir / "bbox-check.yaml"
        plan_path.write_text(
            """
id: bbox-check
kind: geometric
backend: yapcad
check:
  property: bbox
  axis: all
acceptance:
  bbox.width:
    limit: 150.0
    comparison: "<="
  bbox.height:
    limit: 20.0
    comparison: "<="
""",
            encoding="utf-8",
        )

        plan = load_plan(plan_path)
        adapter = YapCADNativeAdapter()
        workspace = pkg_root / "validation" / "results" / plan.plan_id
        result = adapter.run(manifest, plan, workspace)

        assert result.status == "passed"
        assert "bbox.width" in result.metrics
        assert "bbox.height" in result.metrics
        assert result.metrics["bbox.width"] == pytest.approx(100.0, rel=0.01)
        assert result.metrics["bbox.height"] == pytest.approx(10.0, rel=0.01)

    def test_mass_check(self, tmp_path: Path):
        """Test mass calculation with density."""
        solid = _make_test_solid()
        pkg_root, manifest = _create_test_package(tmp_path, solid)

        plan_dir = pkg_root / "validation" / "plans"
        plan_dir.mkdir(parents=True, exist_ok=True)
        plan_path = plan_dir / "mass-check.yaml"
        plan_path.write_text(
            """
id: mass-check
kind: measurement
backend: yapcad
check:
  property: mass
  density_kgm3: 2700
acceptance:
  mass_kg:
    limit: 1.0
    comparison: "<="
    description: "Max mass budget"
""",
            encoding="utf-8",
        )

        plan = load_plan(plan_path)
        adapter = YapCADNativeAdapter()
        workspace = pkg_root / "validation" / "results" / plan.plan_id
        result = adapter.run(manifest, plan, workspace)

        assert result.status == "passed"
        assert "mass_kg" in result.metrics
        # Volume = 100000 mm^3 = 1e-4 m^3
        # Mass = 1e-4 * 2700 = 0.27 kg
        assert result.metrics["mass_kg"] == pytest.approx(0.27, rel=0.01)

    def test_summary_json_written(self, tmp_path: Path):
        """Test that summary.json is written to workspace."""
        solid = _make_test_solid()
        pkg_root, manifest = _create_test_package(tmp_path, solid)

        plan_dir = pkg_root / "validation" / "plans"
        plan_dir.mkdir(parents=True, exist_ok=True)
        plan_path = plan_dir / "volume-check.yaml"
        plan_path.write_text(
            """
id: summary-test
kind: geometric
backend: yapcad
check:
  property: volume
acceptance:
  volume:
    limit: 50000.0
    comparison: ">="
""",
            encoding="utf-8",
        )

        plan = load_plan(plan_path)
        adapter = YapCADNativeAdapter()
        workspace = pkg_root / "validation" / "results" / plan.plan_id
        result = adapter.run(manifest, plan, workspace)

        summary_path = workspace / "summary.json"
        assert summary_path.exists()

        summary = json.loads(summary_path.read_text())
        assert summary["plan_id"] == "summary-test"
        assert summary["status"] == "passed"
        assert "metrics" in summary
        assert "acceptance_results" in summary

    def test_acceptance_results_detail(self, tmp_path: Path):
        """Test detailed acceptance results in summary."""
        solid = _make_test_solid()
        pkg_root, manifest = _create_test_package(tmp_path, solid)

        plan_dir = pkg_root / "validation" / "plans"
        plan_dir.mkdir(parents=True, exist_ok=True)
        plan_path = plan_dir / "detail-check.yaml"
        plan_path.write_text(
            """
id: detail-test
kind: geometric
backend: yapcad
check:
  property: bbox
acceptance:
  bbox.width:
    limit: 150.0
    comparison: "<="
  bbox.diagonal:
    limit: 200.0
    comparison: "<="
""",
            encoding="utf-8",
        )

        plan = load_plan(plan_path)
        adapter = YapCADNativeAdapter()
        workspace = pkg_root / "validation" / "results" / plan.plan_id
        result = adapter.run(manifest, plan, workspace)

        summary_path = workspace / "summary.json"
        summary = json.loads(summary_path.read_text())

        acceptance = summary["acceptance_results"]
        assert "bbox.width" in acceptance
        assert acceptance["bbox.width"]["passed"] is True
        assert acceptance["bbox.width"]["value"] == pytest.approx(100.0, rel=0.01)
        assert acceptance["bbox.width"]["limit"] == 150.0


class TestAcceptanceCriteria:
    """Tests for acceptance criteria evaluation."""

    def test_less_than_or_equal(self, tmp_path: Path):
        """Test <= comparison."""
        solid = _make_test_solid()
        pkg_root, manifest = _create_test_package(tmp_path, solid)

        plan_dir = pkg_root / "validation" / "plans"
        plan_dir.mkdir(parents=True, exist_ok=True)

        # Test passing case - use generous limit since volume may vary slightly
        plan_path = plan_dir / "test.yaml"
        plan_path.write_text(
            """
id: le-pass
kind: geometric
backend: yapcad
check:
  property: volume
acceptance:
  volume:
    limit: 101000.0
    comparison: "<="
""",
            encoding="utf-8",
        )

        plan = load_plan(plan_path)
        adapter = YapCADNativeAdapter()
        workspace = pkg_root / "validation" / "results" / plan.plan_id
        result = adapter.run(manifest, plan, workspace)
        assert result.status == "passed"

    def test_greater_than_or_equal(self, tmp_path: Path):
        """Test >= comparison."""
        solid = _make_test_solid()
        pkg_root, manifest = _create_test_package(tmp_path, solid)

        plan_dir = pkg_root / "validation" / "plans"
        plan_dir.mkdir(parents=True, exist_ok=True)

        plan_path = plan_dir / "test.yaml"
        plan_path.write_text(
            """
id: ge-pass
kind: geometric
backend: yapcad
check:
  property: volume
acceptance:
  volume:
    limit: 100000.0
    comparison: ">="
""",
            encoding="utf-8",
        )

        plan = load_plan(plan_path)
        adapter = YapCADNativeAdapter()
        workspace = pkg_root / "validation" / "results" / plan.plan_id
        result = adapter.run(manifest, plan, workspace)
        assert result.status == "passed"

    def test_approximate_equality(self, tmp_path: Path):
        """Test ~= approximate comparison."""
        solid = _make_test_solid()
        pkg_root, manifest = _create_test_package(tmp_path, solid)

        plan_dir = pkg_root / "validation" / "plans"
        plan_dir.mkdir(parents=True, exist_ok=True)

        plan_path = plan_dir / "test.yaml"
        plan_path.write_text(
            """
id: approx-pass
kind: geometric
backend: yapcad
check:
  property: volume
acceptance:
  volume:
    limit: 100500.0
    comparison: "~="
    tolerance: 1000.0
""",
            encoding="utf-8",
        )

        plan = load_plan(plan_path)
        adapter = YapCADNativeAdapter()
        workspace = pkg_root / "validation" / "results" / plan.plan_id
        result = adapter.run(manifest, plan, workspace)
        assert result.status == "passed"


def _make_assembly():
    """Create a simple assembly (two offset boxes)."""
    from yapcad.geom3d_util import extrude

    # First solid: 50x50x10 at origin
    poly1 = [
        point(0, 0),
        point(50, 0),
        point(50, 50),
        point(0, 50),
        point(0, 0),
    ]
    surf1, _ = poly2surfaceXY(poly1)
    solid1 = extrude(surf1, distance=10.0)
    set_layer(get_solid_metadata(solid1, create=True), "part1")

    # Second solid: 50x50x10 offset by (100, 0, 0)
    poly2 = [
        point(100, 0),
        point(150, 0),
        point(150, 50),
        point(100, 50),
        point(100, 0),
    ]
    surf2, _ = poly2surfaceXY(poly2)
    solid2 = extrude(surf2, distance=10.0)
    set_layer(get_solid_metadata(solid2, create=True), "part2")

    return [solid1, solid2]


def _create_assembly_package(tmp_path: Path, solids):
    """Create a test package with multiple solids."""
    pkg_root = tmp_path / "assembly.ycpkg"
    manifest = create_package_from_entities(
        solids,
        pkg_root,
        name="Assembly Test",
        version="0.1.0",
    )
    manifest.save()
    return pkg_root, manifest


class TestAssemblySupport:
    """Tests for assembly (multi-part) validation."""

    def test_assembly_volume_total(self, tmp_path: Path):
        """Test volume check on assembly computes total."""
        solids = _make_assembly()
        pkg_root, manifest = _create_assembly_package(tmp_path, solids)

        plan_dir = pkg_root / "validation" / "plans"
        plan_dir.mkdir(parents=True, exist_ok=True)
        plan_path = plan_dir / "volume-check.yaml"
        plan_path.write_text(
            """
id: assembly-volume
kind: geometric
backend: yapcad
geometry:
  aggregate: true
check:
  property: volume
acceptance:
  volume:
    limit: 40000.0
    comparison: ">="
""",
            encoding="utf-8",
        )

        plan = load_plan(plan_path)
        adapter = YapCADNativeAdapter()
        workspace = pkg_root / "validation" / "results" / plan.plan_id
        result = adapter.run(manifest, plan, workspace)

        assert result.status == "passed"
        # Two 50x50x10 boxes = 2 * 25000 = 50000 mm^3
        assert result.metrics["volume"] == pytest.approx(50000.0, rel=0.05)
        assert result.metrics["part_count"] == 2

    def test_assembly_bbox_combined(self, tmp_path: Path):
        """Test bounding box on assembly computes combined extent."""
        solids = _make_assembly()
        pkg_root, manifest = _create_assembly_package(tmp_path, solids)

        plan_dir = pkg_root / "validation" / "plans"
        plan_dir.mkdir(parents=True, exist_ok=True)
        plan_path = plan_dir / "bbox-check.yaml"
        plan_path.write_text(
            """
id: assembly-bbox
kind: geometric
backend: yapcad
geometry:
  aggregate: true
check:
  property: bbox
acceptance:
  bbox.width:
    limit: 200.0
    comparison: "<="
""",
            encoding="utf-8",
        )

        plan = load_plan(plan_path)
        adapter = YapCADNativeAdapter()
        workspace = pkg_root / "validation" / "results" / plan.plan_id
        result = adapter.run(manifest, plan, workspace)

        assert result.status == "passed"
        # Width spans from 0 to 150
        assert result.metrics["bbox.width"] == pytest.approx(150.0, rel=0.01)
        assert result.metrics["part_count"] == 2

    def test_assembly_mass_total(self, tmp_path: Path):
        """Test mass check on assembly computes total mass."""
        solids = _make_assembly()
        pkg_root, manifest = _create_assembly_package(tmp_path, solids)

        plan_dir = pkg_root / "validation" / "plans"
        plan_dir.mkdir(parents=True, exist_ok=True)
        plan_path = plan_dir / "mass-check.yaml"
        plan_path.write_text(
            """
id: assembly-mass
kind: measurement
backend: yapcad
geometry:
  aggregate: true
check:
  property: mass
  density_kgm3: 2700
acceptance:
  mass_kg:
    limit: 1.0
    comparison: "<="
""",
            encoding="utf-8",
        )

        plan = load_plan(plan_path)
        adapter = YapCADNativeAdapter()
        workspace = pkg_root / "validation" / "results" / plan.plan_id
        result = adapter.run(manifest, plan, workspace)

        assert result.status == "passed"
        # Volume = 50000 mm^3 = 5e-5 m^3, mass = 5e-5 * 2700 = 0.135 kg
        assert result.metrics["mass_kg"] == pytest.approx(0.135, rel=0.05)
        assert result.metrics["part_count"] == 2


class TestCentroidCheck:
    """Tests for centroid calculation."""

    def test_centroid_single_solid(self, tmp_path: Path):
        """Test centroid check on a single solid."""
        solid = _make_test_solid()
        pkg_root, manifest = _create_test_package(tmp_path, solid)

        plan_dir = pkg_root / "validation" / "plans"
        plan_dir.mkdir(parents=True, exist_ok=True)
        plan_path = plan_dir / "centroid-check.yaml"
        plan_path.write_text(
            """
id: centroid-test
kind: measurement
backend: yapcad
check:
  property: centroid
acceptance:
  centroid.x:
    limit: 100.0
    comparison: "<="
  centroid.y:
    limit: 100.0
    comparison: "<="
""",
            encoding="utf-8",
        )

        plan = load_plan(plan_path)
        adapter = YapCADNativeAdapter()
        workspace = pkg_root / "validation" / "results" / plan.plan_id
        result = adapter.run(manifest, plan, workspace)

        assert result.status == "passed"
        # Centroid of 100x100x10 box at origin should be at (50, 50, 5)
        assert "centroid.x" in result.metrics
        assert "centroid.y" in result.metrics
        assert "centroid.z" in result.metrics
        assert result.metrics["centroid.x"] == pytest.approx(50.0, rel=0.1)
        assert result.metrics["centroid.y"] == pytest.approx(50.0, rel=0.1)
        assert result.metrics["centroid.z"] == pytest.approx(5.0, rel=0.1)


def _write_bbox_plan(pkg_root: Path, plan_id: str, acceptance: str) -> Path:
    plan_dir = pkg_root / "validation" / "plans"
    plan_dir.mkdir(parents=True, exist_ok=True)
    plan_path = plan_dir / f"{plan_id}.yaml"
    plan_path.write_text(
        f"""
id: {plan_id}
kind: geometric
backend: yapcad
check:
  property: bbox
  units: mm
acceptance:
{acceptance}
""",
        encoding="utf-8",
    )
    return plan_path


class TestUnmatchedCriteria:
    """A criterion naming a metric the backend did not produce can't pass."""

    def test_unmatched_criterion_is_error(self, tmp_path: Path):
        solid = _make_test_solid()
        pkg_root, manifest = _create_test_package(tmp_path, solid)
        # The backend emits bbox.x_mm and bbox.width, not bbox.x.
        plan_path = _write_bbox_plan(
            pkg_root, "bbox-typo", "  bbox.x:\n    limit: 1.0\n"
        )

        plan = load_plan(plan_path)
        workspace = pkg_root / "validation" / "results" / plan.plan_id
        result = YapCADNativeAdapter().run(manifest, plan, workspace)

        assert result.status == "error"
        detail = result.summary["statusDetail"]
        assert "'bbox.x'" in detail
        assert "bbox.x_mm" in detail and "bbox.width" in detail
        (entry,) = result.summary["unevaluated_criteria"]
        assert entry["criterion"] == "bbox.x"
        assert "bbox.x_mm" in entry["available_metrics"]
        assert result.summary["acceptance_results"]["bbox.x"]["passed"] is None

    def test_unmatched_criterion_outranks_passing_ones(self, tmp_path: Path):
        solid = _make_test_solid()
        pkg_root, manifest = _create_test_package(tmp_path, solid)
        plan_path = _write_bbox_plan(
            pkg_root,
            "bbox-mixed",
            "  bbox.width:\n    limit: 150.0\n"
            "  bbox.lenght:\n    limit: 150.0\n",
        )

        plan = load_plan(plan_path)
        workspace = pkg_root / "validation" / "results" / plan.plan_id
        result = YapCADNativeAdapter().run(manifest, plan, workspace)

        assert result.status == "error"
        assert "'bbox.lenght'" in result.summary["statusDetail"]
        width = result.summary["acceptance_results"]["bbox.width"]
        assert width["passed"] is True

    @pytest.mark.parametrize(
        "limit, expected", [(150.0, "passed"), (1.0, "failed")]
    )
    def test_matched_criterion_unchanged(self, tmp_path, limit, expected):
        solid = _make_test_solid()
        pkg_root, manifest = _create_test_package(tmp_path, solid)
        plan_path = _write_bbox_plan(
            pkg_root, f"bbox-{expected}", f"  bbox.x_mm:\n    limit: {limit}\n"
        )

        plan = load_plan(plan_path)
        workspace = pkg_root / "validation" / "results" / plan.plan_id
        result = YapCADNativeAdapter().run(manifest, plan, workspace)

        assert result.status == expected
        assert "unevaluated_criteria" not in result.summary

    @pytest.mark.parametrize("backend", ["calculix", "fenics"])
    def test_solver_backends_share_the_rule(self, backend):
        adapter_cls = get_backend(backend)
        if adapter_cls is None:
            pytest.skip(f"{backend} backend not importable")
        metrics = {"displacement.max_mm": 0.5}

        def evaluate(key, limit):
            return adapter_cls()._evaluate_acceptance(
                metrics, {key: {"limit": limit}}
            )

        outcome = evaluate("stress.max", 1.0)
        assert outcome["status"] == "error"
        assert "displacement.max_mm" in outcome["statusDetail"]

        # The existing "_mm" suffix lookup still matches.
        assert evaluate("displacement.max", 1.0)["status"] == "passed"
        assert evaluate("displacement.max", 0.1)["status"] == "failed"


class TestAnalyzeResultFile:
    """The file analyze_package writes is the documented result format."""

    @pytest.mark.parametrize(
        "acceptance, expected",
        [
            ("  bbox.x_mm:\n    limit: 150.0\n", "passed"),
            ("  bbox.x_mm:\n    limit: 1.0\n", "failed"),
            ("  bbox.x:\n    limit: 1.0\n", "error"),
        ],
    )
    def test_written_file_validates(self, tmp_path, acceptance, expected):
        from yapcad.package import PackageManifest
        from yapcad.package.analysis import validate_result_file
        from yapcad.package.analysis.cli import main

        solid = _make_test_solid()
        pkg_root, _ = _create_test_package(tmp_path, solid)
        plan_id = f"cli-{expected}"
        plan_path = _write_bbox_plan(pkg_root, plan_id, acceptance)

        plan_arg = str(plan_path.relative_to(pkg_root))
        assert main([str(pkg_root), "--plan", plan_arg]) == 0
        result_path = (
            pkg_root / "validation" / "results" / plan_id / "summary.json"
        )

        report = validate_result_file(result_path)
        assert report.valid, report.errors
        assert not report.warnings, report.warnings

        doc = json.loads(result_path.read_text())
        assert doc["plan_id"] == plan_id
        assert doc["status"] == expected
        criterion = acceptance.split(":")[0].strip()
        assert set(doc["acceptance_results"]) == {criterion}
        if expected == "error":
            assert "bbox.x" in doc["notes"] and "bbox.x_mm" in doc["notes"]
            assert doc["errors"]

        results = PackageManifest.load(pkg_root).data["validation"]["results"]
        entry = next(item for item in results if item["plan"] == plan_id)
        assert entry["status"] == expected
        assert entry["summary"]["statusDetail"] == doc["notes"]

    def test_metadata_only_file_validates(self, tmp_path: Path):
        from yapcad.package.analysis import validate_result_file
        from yapcad.package.analysis.cli import analyze_package

        solid = _make_test_solid()
        pkg_root, _ = _create_test_package(tmp_path, solid)
        plan_path = pkg_root / "validation" / "plans" / "remote.yaml"
        plan_path.parent.mkdir(parents=True, exist_ok=True)
        plan_path.write_text(
            "id: remote\nkind: fea\nbackend: comsol\n", encoding="utf-8"
        )

        result_path = analyze_package(
            pkg_root, plan_path.relative_to(pkg_root)
        )
        assert validate_result_file(result_path).valid
        assert json.loads(result_path.read_text())["status"] == "pending"
