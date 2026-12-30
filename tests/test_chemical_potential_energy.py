"""Regression tests for the chemical potential energy of solutions."""

from typing import Literal

import numpy as np
import pytest

from pyEQL.phreeqc import IS_AVAILABLE
from pyEQL.solution import Solution


@pytest.mark.parametrize(
    "engine",
    [
        "ideal",
        pytest.param("native", marks=pytest.mark.skipif(not IS_AVAILABLE, reason="IPhreeqc extension unavailable")),
    ],
)
@pytest.mark.parametrize("activity_correction", [True, False])
@pytest.mark.parametrize("add_after_creation", [True, False])
def test_zero_mole_component(
    engine: Literal["ideal", "native"], activity_correction: bool, add_after_creation: bool
) -> None:
    solutes = {"Na+": "0.1 mol", "Cl-": "0.1 mol"}
    reference = Solution(solutes, engine=engine)
    if add_after_creation:
        solution = Solution(solutes, engine=engine)
        solution.set_amount("K+", "0 mol")
    else:
        solution = Solution({**solutes, "K+": "0 mol"}, engine=engine)

    assert "K[+1]" in solution.components
    assert solution.get_amount("K+", "mol").magnitude == 0
    expected = reference.get_chemical_potential_energy(activity_correction).to("J").magnitude

    with np.errstate(divide="raise", invalid="raise"):
        result = solution.get_chemical_potential_energy(activity_correction).to("J").magnitude

    assert np.isfinite(result)
    assert result == pytest.approx(expected)
