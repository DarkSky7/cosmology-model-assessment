"""Unit tests for the Cobaya wrapper's own bookkeeping (no sampling needed).

These are the parts that can be wrong silently: a registry that does not contain
the model a script names, an info block with the wrong key, or a wrapper that
accepts a model name it does not know and quietly runs LambdaCDM instead.
"""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from cosmoviability.cobaya_theory import (  # noqa: E402
    MODEL_REGISTRY, TabulatedW, theory_block)

MODELS = Path(__file__).resolve().parent.parent / "cosmoviability" / "models.py"


def test_registry_contains_the_models_the_scripts_name():
    for name in ("LCDM", "HolographicDE", "TabulatedH"):
        assert name in MODEL_REGISTRY
        assert hasattr(MODEL_REGISTRY[name], "E")


def test_registry_classes_are_the_model_classes():
    src = MODELS.read_text(encoding="utf-8")
    for name, cls in MODEL_REGISTRY.items():
        assert ("class %s(" % name) in src
        assert cls.__name__ == name


def test_theory_block_names_the_dotted_path():
    block = theory_block(model="HolographicDE", knobs=["c"], n_a=32)
    assert list(block) == ["cosmoviability.cobaya_theory.TabulatedW"]
    info = block["cosmoviability.cobaya_theory.TabulatedW"]
    assert info == {"model": "HolographicDE", "knobs": ["c"], "n_a": 32}


def test_theory_block_omits_knobs_when_not_given():
    info = theory_block()["cosmoviability.cobaya_theory.TabulatedW"]
    assert info["model"] == "HolographicDE"
    assert "knobs" not in info          # the model's free_knobs are the default


@pytest.mark.parametrize("bad", ["NotAModel", "", None])
def test_unknown_model_is_refused_at_setup(bad):
    # Raised before CAMB is imported, so this stays an offline test.
    # A Cobaya component takes ONE positional info dict, not keyword args.
    with pytest.raises(ValueError):
        TabulatedW({"model": bad, "knobs": []})


def test_missing_model_name_is_refused():
    with pytest.raises(ValueError):
        TabulatedW({"knobs": []})
