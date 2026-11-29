"""Discover spectra for rebuilding the G23 passband cache."""
import re
from dataclasses import dataclass
from pathlib import Path

SPEC_BASE_DIR = Path(__file__).resolve().parents[1] / "r500"
SPEC_RE = re.compile(
    r"bosz2024_(?P<kind>ms|mp)_"
    r"t(?P<teff>\d+)_"
    r"g(?P<logg>[+-]\d+\.\d+)_"
    r"m(?P<mh>[+-]\d+\.\d+)_"
    r"a\+0\.00_c\+0\.00_v4_r500_resam\.txt\.gz$"
)


@dataclass
class SpectrumMeta:
    path: Path
    kind: str
    teff: float
    logg: float
    mh: float


def scan_bosz_spectra(
    spec_base_dir: Path = SPEC_BASE_DIR,
    teff_range: tuple[float, float] = (4000.0, 7500.0),
    logg_range: tuple[float, float] = (0.5, 3.5),
    mh_range: tuple[float, float] = (-1.5, 0.5),
) -> list[SpectrumMeta]:
    """Find downloaded ms/mp, a0/c0/v4 BOSZ spectra in the selected range."""
    spectra: list[SpectrumMeta] = []

    for path in spec_base_dir.rglob("*.txt.gz"):
        m = SPEC_RE.match(path.name)
        if not m:
            continue

        teff = float(m.group("teff"))
        logg = float(m.group("logg"))
        mh = float(m.group("mh"))

        if not (teff_range[0] <= teff <= teff_range[1]):
            continue
        if not (logg_range[0] <= logg <= logg_range[1]):
            continue
        if not (mh_range[0] <= mh <= mh_range[1]):
            continue

        spectra.append(
            SpectrumMeta(
                path=path,
                kind=m.group("kind"),
                teff=teff,
                logg=logg,
                mh=mh,
            )
        )

    spectra.sort(key=lambda x: (x.mh, x.teff, x.logg, x.kind, str(x.path)))
    return spectra
