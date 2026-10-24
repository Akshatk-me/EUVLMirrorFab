"""Download CXRO/Henke atomic scattering factor tables (f1, f2) for the
elements we need, into data/raw_nff/.

Why f1/f2 and not tabulated n,k?  Because in the EUV the refractive index of
*any* material is built from the atomic scattering factors of its constituent
elements plus a density.  Downloading f1/f2 means we can model alloys and
compounds (MoSi2, SiO2, B4C, oxidised Ru) that no table ships directly, and it
keeps the physics visible instead of hidden behind a lookup.

Source: B.L. Henke, E.M. Gullikson, J.C. Davis, At. Data Nucl. Data Tables 54
(1993) 181.  Files live at https://henke.lbl.gov/optical_constants/sf/<el>.nff
"""

from __future__ import annotations

import urllib.request
from pathlib import Path

BASE = "https://henke.lbl.gov/optical_constants/sf/{el}.nff"
RAW = Path(__file__).resolve().parents[1] / "data" / "raw_nff"

# Elements needed for: Mo, Si, MoSi2/Mo5Si3 interlayers, SiO2 native oxide,
# Ru/Rh/TiO2 caps, B4C diffusion barriers, C contamination, Nb/Zr alternatives.
ELEMENTS = [
    "mo", "si", "ru", "c", "b", "o", "n",      # core stack + barriers + contamination
    "rh", "ti", "zr", "nb", "y",               # cap / alternative-pair candidates
    "h",                                       # for hydrocarbon contamination models
]


def fetch(el: str, force: bool = False) -> Path:
    RAW.mkdir(parents=True, exist_ok=True)
    out = RAW / f"{el}.nff"
    if out.exists() and not force:
        return out
    url = BASE.format(el=el)
    with urllib.request.urlopen(url, timeout=30) as r:
        body = r.read().decode("utf-8", "replace")
    # Two header styles exist in the archive: a literal "E(eV) f1 f2" line,
    # and a free-text provenance line ("nb, Z=41, updated in 2023 ...").
    # Accept either; reject HTML error pages.
    if "<" in body[:200] or body.count("\n") < 50:
        raise RuntimeError(f"{el}: unexpected response from {url}")
    out.write_text(body)
    return out


def main() -> None:
    for el in ELEMENTS:
        try:
            p = fetch(el)
            n = sum(1 for _ in p.open()) - 1
            print(f"  {el:3s}  {n:4d} energy points  -> {p.relative_to(RAW.parents[1])}")
        except Exception as exc:  # noqa: BLE001 - report and continue
            print(f"  {el:3s}  FAILED: {exc}")


if __name__ == "__main__":
    main()
