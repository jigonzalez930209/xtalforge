"""ML inference, ONNX and selection validation (Task 24.13.4)."""

import json
import math
from pathlib import Path

import pytest

xtalforge = pytest.importorskip("xtalforge")
numpy = pytest.importorskip("numpy")

ROOT = Path(__file__).parents[3]
MODEL_PATH = ROOT / "crates" / "xtalforge-ml" / "data" / "onnx_linear.onnx"
MODEL = {
    "name": "linear",
    "weights": [0.1, -0.2, 0.3, -0.15, 0.05, 0.25],
    "bias": 0.5,
    "mean": [],
    "scale": [],
}
INPUTS = [
    [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, 0.0, 2.0, 0.0, 0.0],
    [1.0, -2.0, 3.0, -4.0, 5.0, -6.0],
    [0.5, 0.25, -0.75, 1.5, -1.25, 2.5],
]


def _linear(features: list[float], model: dict = MODEL) -> float:
    values = numpy.asarray(features, dtype=float)
    if model["mean"]:
        values = values - numpy.asarray(model["mean"], dtype=float)
    if model["scale"]:
        values = values / numpy.asarray(model["scale"], dtype=float)
    return float(numpy.dot(model["weights"], values) + model["bias"])


def _uncertainty_reference(
    features: list[list[float]], uncertainties: list[float], batch: int
) -> list[int]:
    order = sorted(
        range(len(features)), key=lambda index: (-uncertainties[index], index)
    )[:batch]
    return sorted(order)


def _farthest_reference(features: list[list[float]], batch: int) -> list[int]:
    points = numpy.asarray(features, dtype=float)
    count = min(batch, len(points))
    if count == 0:
        return []
    selected = [0]
    while len(selected) < count:
        best = None
        best_distance = -1.0
        for index in range(len(points)):
            if index in selected:
                continue
            nearest = min(
                float(numpy.linalg.norm(points[index] - points[other]))
                for other in selected
            )
            if nearest > best_distance:
                best_distance = nearest
                best = index
        if best is None:
            break
        selected.append(best)
    return sorted(selected)


def _diversity_reference(
    features: list[list[float]],
    uncertainties: list[float],
    batch: int,
    radius: float,
) -> list[int]:
    points = numpy.asarray(features, dtype=float)
    order = sorted(
        range(len(points)), key=lambda index: (-uncertainties[index], index)
    )
    selected: list[int] = []
    for index in order:
        if len(selected) >= batch:
            break
        far_enough = all(
            float(numpy.linalg.norm(points[index] - points[other])) >= radius
            for other in selected
        )
        if far_enough:
            selected.append(index)
    return sorted(selected)


def test_onnx_predict_matches_onnxruntime() -> None:
    onnxruntime = pytest.importorskip("onnxruntime")
    session = onnxruntime.InferenceSession(str(MODEL_PATH))
    for features in INPUTS:
        reference = session.run(
            None, {"features": numpy.asarray([features], dtype=numpy.float32)}
        )[0].reshape(-1)
        actual = xtalforge.onnx_predict(str(MODEL_PATH), features, 6)
        assert numpy.allclose(actual, reference, atol=1e-6, rtol=0.0), (
            f"ONNX prediction {actual} differs from onnxruntime {reference}"
        )
        assert actual == xtalforge.onnx_predict(str(MODEL_PATH), features, 6)

    poscar = "C2\n1.0\n20 0 0\n0 20 0\n0 0 20\nC\n2\nDirect\n0 0 0\n0.1 0 0\n"
    reference = session.run(
        None,
        {
            "features": numpy.asarray(
                [[0.0, 0.0, 0.0, 2.0, 0.0, 0.0]], dtype=numpy.float32
            )
        },
    )[0].reshape(-1)[0]
    energy = xtalforge.onnx_energy(poscar, str(MODEL_PATH), 6)
    assert abs(energy - float(reference)) < 1e-6


def test_ml_predict_matches_the_numpy_linear_model() -> None:
    for features in INPUTS:
        actual = xtalforge.ml_predict(json.dumps(MODEL), features)
        expected = _linear(features)
        assert actual["name"] == "linear"
        assert abs(actual["value"] - expected) < 1e-12
        assert actual == xtalforge.ml_predict(json.dumps(MODEL), features)

    scaled = {
        "name": "scaled",
        "weights": [2.0, -1.0],
        "bias": 0.25,
        "mean": [1.0, 2.0],
        "scale": [2.0, 4.0],
    }
    features = [3.0, 10.0]
    actual = xtalforge.ml_predict(json.dumps(scaled), features)
    expected = _linear(features, scaled)
    assert abs(actual["value"] - expected) < 1e-12


def test_ml_select_matches_the_numpy_criteria() -> None:
    features = [
        [0.0, 0.0],
        [1.0, 0.0],
        [5.0, 5.0],
        [5.1, 5.0],
        [0.0, 1.0],
        [9.0, 9.0],
        [9.2, 9.1],
    ]
    uncertainties = [0.1, 0.9, 0.2, 0.8, 0.6, 0.4, 0.3]
    for batch in (1, 2, 4, 20):
        expected = _uncertainty_reference(features, uncertainties, batch)
        actual = xtalforge.ml_select(features, uncertainties, batch, "uncertainty")
        assert actual == expected
        assert actual == xtalforge.ml_select(
            features, uncertainties, batch, "uncertainty"
        )

        expected = _farthest_reference(features, batch)
        actual = xtalforge.ml_select(features, uncertainties, batch, "farthest_point")
        assert actual == expected

        for radius in (0.0, 0.5, 2.0):
            expected = _diversity_reference(features, uncertainties, batch, radius)
            actual = xtalforge.ml_select(
                features, uncertainties, batch, "diversity", radius
            )
            assert actual == expected


def test_ml_active_workflow_is_deterministic() -> None:
    document = xtalforge.ml_active_workflow("al", "d.jsonl", "m.json", 4, 2)
    assert document == xtalforge.ml_active_workflow("al", "d.jsonl", "m.json", 4, 2)
    steps = document["steps"]
    assert [step["verb"] for step in steps if "verb" in step] == [
        "search",
        "ml_predict",
        "ml_select",
        "ml_append",
    ]
    assert steps[1]["arguments"]["options"]["seed"] == 0
    assert steps[3]["arguments"]["batch"] == 4
    assert steps[3]["arguments"]["rounds"] == 2


def test_ml_predict_dataset() -> None:
    text = (ROOT / "tests" / "external" / "tmqm" / "REJFUL_tmQM.xyz").read_text()
    imported = xtalforge.ml_import(text, "extxyz", "tmqm")
    model = json.dumps(
        {
            "name": "linear",
            "weights": [0.01] * 50,
            "bias": 0.0,
            "mean": [],
            "scale": [],
        }
    )
    result = xtalforge.ml_predict_dataset(imported["dataset"], model)
    prediction = result["prediction"]
    assert prediction["ids"] == ["extxyz-0"]
    assert len(prediction["predictions"]) == 1
    assert math.isfinite(prediction["predictions"][0])
