import pytest

from smh.radiative_transfer.moog.synthesis import _parse_single_spectrum


def test_parse_single_spectrum_rejects_empty_samples():
    lines = [
        "MODEL: test\n",
        "5000.00 5000.02 0.01 0.01\n",
    ]

    with pytest.raises(
        ValueError,
        match=r"no samples for 5000\.000-5000\.020 Angstroms",
    ):
        _parse_single_spectrum(lines)
