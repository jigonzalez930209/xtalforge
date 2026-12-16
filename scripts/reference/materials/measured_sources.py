"""Measured-data source manifest and NIST SRM certificate values (Task 24.1.5).

The measured sources in this task are mostly not redistributable.  This script
records their licence, citation, access URL and on-demand download policy in
``tests/reference/materials/measured_sources.json`` and the certified NIST SRM
cells in ``tests/reference/materials/srm_certificates.json``.  No measured
pattern or isotherm file is copied into the repository.
"""

from __future__ import annotations

import argparse
import sys
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

SOURCES = [
    {
        "id": "nist_srm_certificates",
        "title": "NIST SRM 640f Si, 660c LaB6 and 676a Al2O3 certificate values",
        "licence": "NIST Standard Reference Material certificates: US Government work; certificate PDFs are fetched on demand and not redistributed",
        "url": "https://tsapps.nist.gov/srmext/certificates/",
        "citation": "NIST SRM 640f (2019), SRM 660c (2015) and SRM 676a (2015) certificates; certified values are recorded in srm_certificates.json",
        "download_urls": [
            "https://tsapps.nist.gov/srmext/certificates/archives/640f.pdf",
            "https://tsapps.nist.gov/srmext/certificates/660c.pdf",
            "https://tsapps.nist.gov/srmext/certificates/676a.pdf",
        ],
        "redistributable": False,
        "on_demand": True,
        "bundled": False,
        "notes": "Certified values at 22.5 C: Si a=5.431144(80) A; LaB6 a=4.156826(80) A; Al2O3 a=4.759355(80) A and c=12.99231(150) A.",
    },
    {
        "id": "cpd_pbso4_round_robin",
        "title": "CPD PbSO4 Rietveld round-robin X-ray and neutron patterns",
        "licence": "GSAS-II open-source licence for the distributed test inputs (UChicago Argonne); IUCr CPD round-robin research data are not redistributed",
        "url": "https://github.com/AdvancedPhotonSource/GSAS-II/tree/master/tests/testinp",
        "citation": "GSAS-II tests/testinp/PBSO4.XRA and PBSO4.CWN; IUCr CPD PbSO4 round robin",
        "download_urls": [
            "https://raw.githubusercontent.com/AdvancedPhotonSource/GSAS-II/master/tests/testinp/PBSO4.XRA",
            "https://raw.githubusercontent.com/AdvancedPhotonSource/GSAS-II/master/tests/testinp/PBSO4.CWN",
        ],
        "redistributable": False,
        "on_demand": True,
        "bundled": False,
        "notes": "Measured X-ray and neutron PbSO4 patterns for Task 24.5.15; download to target/measured/ for local refinements.",
    },
    {
        "id": "rruff_minerals",
        "title": "RRUFF quartz, calcite and corundum measured references",
        "licence": "RRUFF database: free for research and non-commercial use; redistribution requires permission; not bundled",
        "url": "https://rruff.info/",
        "citation": "RRUFF Project, University of Arizona; mineral-specific measured powder and Raman references",
        "download_urls": [],
        "redistributable": False,
        "on_demand": True,
        "bundled": False,
        "notes": "Query quartz, calcite and corundum records and download measured patterns on demand; licence checked before redistribution.",
    },
    {
        "id": "gsas2_tutorial_data",
        "title": "GSAS-II tutorial and example powder data",
        "licence": "GSAS-II open-source licence (UChicago Argonne); tutorial data not redistributed",
        "url": "https://github.com/AdvancedPhotonSource/GSAS-II-tutorials",
        "citation": "GSAS-II tutorials, Advanced Photon Source, Argonne National Laboratory",
        "download_urls": [],
        "redistributable": False,
        "on_demand": True,
        "bundled": False,
        "notes": "Download tutorial patterns on demand for measured-data cross-checks.",
    },
    {
        "id": "nist_isodb_isotherms",
        "title": "NIST/ARPA-E ISODB isotherms for HKUST-1, MOF-5, ZIF-8 and UiO-66",
        "licence": "NIST Standard Reference Database 205 (ISODB), public data; citation required; not redistributed",
        "url": "https://adsorption.nist.gov/isodb/index.php#apis",
        "citation": "NIST/ARPA-E Database of Novel and Emerging Adsorbent Materials (NIST SRD-205), https://adsorption.nist.gov/isodb/",
        "download_urls": [],
        "redistributable": False,
        "on_demand": True,
        "bundled": False,
        "notes": "Query the ISODB API for CO2, CH4 and N2 isotherms on HKUST-1, MOF-5, ZIF-8 and UiO-66; export only derived comparison summaries.",
    },
    {
        "id": "iza_framework_data",
        "title": "IZA framework ring sizes, T-atom counts and topology codes",
        "licence": "IZA Structure Commission database: free academic access with citation; not redistributed",
        "url": "https://www.iza-structure.org/databases/",
        "citation": "International Zeolite Association Structure Commission, Database of Zeolite Structures",
        "download_urls": [],
        "redistributable": False,
        "on_demand": True,
        "bundled": False,
        "notes": "Download the IZA framework data on demand; the committed simplified LTA/FAU/SOD CIFs stay a small validation subset.",
    },
    {
        "id": "magndata",
        "title": "MAGNDATA magnetic structures (Bilbao Crystallographic Server)",
        "licence": "Bilbao Crystallographic Server, free academic access with citation; 46-entry validation subset committed, full catalogue on demand",
        "url": "https://cryst.ehu.es/magndata/",
        "citation": "Gallego et al., J. Appl. Cryst. 49 (2016) 1750-1776, https://doi.org/10.1107/S1600576716012863",
        "download_urls": [],
        "redistributable": False,
        "on_demand": True,
        "bundled": True,
        "notes": "tests/external/magndata/ contains 46 entries with their original citations; additional entries are downloaded on demand.",
    },
]

CERTIFICATES = [
    {
        "id": "SRM 640f",
        "material": "Si",
        "certificate_url": "https://tsapps.nist.gov/srmext/certificates/archives/640f.pdf",
        "certificate_date": "2019-02-26",
        "temperature_C": 22.5,
        "wavelength_A": 1.5405929,
        "cell": [5.431144, 5.431144, 5.431144, 90.0, 90.0, 90.0],
        "uncertainty_A": [8e-6, 8e-6, 8e-6, 0.0, 0.0, 0.0],
        "note": "Certified lattice parameter 0.5431144(80) nm at 22.5 C.",
    },
    {
        "id": "SRM 660c",
        "material": "LaB6",
        "certificate_url": "https://tsapps.nist.gov/srmext/certificates/660c.pdf",
        "certificate_date": "2015-10-29",
        "temperature_C": 22.5,
        "wavelength_A": 1.5405929,
        "cell": [4.156826, 4.156826, 4.156826, 90.0, 90.0, 90.0],
        "uncertainty_A": [8e-6, 8e-6, 8e-6, 0.0, 0.0, 0.0],
        "note": "Certified lattice parameter 0.4156826(80) nm at 22.5 C.",
    },
    {
        "id": "SRM 676a",
        "material": "Al2O3",
        "certificate_url": "https://tsapps.nist.gov/srmext/certificates/676a.pdf",
        "certificate_date": "2015-11-04",
        "temperature_C": 22.5,
        "wavelength_A": 1.5405929,
        "cell": [4.759355, 4.759355, 12.99231, 90.0, 90.0, 120.0],
        "uncertainty_A": [8e-5, 8e-5, 1.5e-4, 0.0, 0.0, 0.0],
        "note": "Certified hexagonal a=0.4759355(80) nm and c=1.299231(150) nm at 22.5 C.",
    },
]


def download_source(source: dict, output: Path | None) -> int:
    urls = source.get("download_urls", [])
    if not urls:
        print(
            f"{source['id']}: no direct file URL; open {source['url']} "
            f"({source['citation']}) and follow: {source['notes']}",
            file=sys.stderr,
        )
        return 1
    target = output or Path("target") / "measured" / source["id"]
    target.mkdir(parents=True, exist_ok=True)
    for url in urls:
        name = url.rstrip("/").rsplit("/", 1)[-1] or "download"
        destination = target / name
        with urllib.request.urlopen(url, timeout=120) as response:
            destination.write_bytes(response.read())
        print(f"downloaded {source['id']}: {destination} ({destination.stat().st_size} bytes)")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    parser.add_argument("--list", action="store_true", help="print the curated source catalogue")
    parser.add_argument("--download", metavar="ID", help="fetch one source's direct files into target/measured/")
    parser.add_argument("--output", type=Path, help="directory for --download")
    arguments = parser.parse_args()
    if arguments.list:
        for source in SOURCES:
            print(f"{source['id']}\t{source['licence']}\t{source['url']}")
        return 0
    if arguments.download:
        source = next((item for item in SOURCES if item["id"] == arguments.download), None)
        if source is None:
            print(f"unknown measured source {arguments.download!r}", file=sys.stderr)
            return 1
        return download_source(source, arguments.output)
    tool_versions = {
        **common.versions("xtalforge"),
        "nist-srm": "640f, 660c, 676a",
        "nist-isodb": "SRD-205",
        "gsas-ii": "5.11.2",
    }
    sources = common.envelope(
        generator="scripts/reference/materials/measured_sources.py",
        command="python scripts/reference/materials/measured_sources.py",
        inputs=[],
        tool_versions=tool_versions,
        tolerances={"catalogue_completeness": 1.0},
        cases=SOURCES,
    )
    certificates = common.envelope(
        generator="scripts/reference/materials/measured_sources.py",
        command="python scripts/reference/materials/measured_sources.py",
        inputs=[],
        tool_versions=tool_versions,
        tolerances={"two_theta_degrees": 1e-4},
        cases=CERTIFICATES,
    )
    first = common.finish(
        "materials", "measured_sources", sources, check=arguments.check
    )
    second = common.finish(
        "materials", "srm_certificates", certificates, check=arguments.check
    )
    return first or second


if __name__ == "__main__":
    raise SystemExit(main())
