"""Reference molecule geometries and NIST CCCBDB citations (Task 24.1.4).

The experimental Cartesian coordinates are copied from the NIST CCCBDB
Release 22 pages listed in each entry; the generator writes them as committed
XYZ fixtures and records the citation in `tests/reference/materials/molecules.json`.
"""

from __future__ import annotations

CCCBDB_DATABASE = (
    "NIST Computational Chemistry Comparison and Benchmark Database (CCCBDB), "
    "Standard Reference Database 101, Release 22 (May 2022)"
)

HERZBERG = {
    "reference": "1966Herzberg",
    "text": (
        "G. Herzberg, Electronic Spectra and Electronic Structure of "
        "Polyatomic Molecules, Van Nostrand, New York, 1966."
    ),
    "doi": None,
}

CCCBDB = {
    "co2": {
        "casno": 124389,
        "smiles": "O=C=O",
        "citation": HERZBERG,
        "points": [
            ("C", 0.0, 0.0, 0.0),
            ("O", 0.0, 0.0, 1.1621),
            ("O", 0.0, 0.0, -1.1621),
        ],
    },
    "hcn": {
        "casno": 74908,
        "smiles": "C#N",
        "citation": HERZBERG,
        "points": [
            ("C", 0.0, 0.0, 0.0),
            ("H", 0.0, 0.0, 1.064),
            ("N", 0.0, 0.0, -1.156),
        ],
    },
    "water": {
        "casno": 7732185,
        "smiles": "O",
        "citation": {
            "reference": "1979Hoy/Bun:1",
            "text": (
                "A. R. Hoy, P. R. Bunker, A precise solution of the rotation "
                "bending Schrodinger equation for a triatomic molecule with "
                "application to the water molecule, J. Mol. Spectrosc. 74 "
                "(1979) 1-8."
            ),
            "doi": "10.1016/0022-2852(79)90019-5",
        },
        "points": [
            ("O", 0.0, 0.0, 0.1173),
            ("H", 0.0, 0.7572, -0.4692),
            ("H", 0.0, -0.7572, -0.4692),
        ],
    },
    "ammonia": {
        "casno": 7664417,
        "smiles": "N",
        "citation": HERZBERG,
        "points": [
            ("N", 0.0, 0.0, 0.0),
            ("H", 0.0, -0.9377, -0.3816),
            ("H", 0.8121, 0.4689, -0.3816),
            ("H", -0.8121, 0.4689, -0.3816),
        ],
    },
    "methane": {
        "casno": 74828,
        "smiles": "C",
        "citation": {
            "reference": "1979Hir:213",
            "text": (
                "E. Hirota, Anharmonic potential function and equilibrium "
                "structure of methane, J. Mol. Spectrosc. 77 (1979) 213-221."
            ),
            "doi": "10.1016/0022-2852(79)90103-6",
        },
        "points": [
            ("C", 0.0, 0.0, 0.0),
            ("H", 0.6276, 0.6276, 0.6276),
            ("H", 0.6276, -0.6276, -0.6276),
            ("H", -0.6276, 0.6276, -0.6276),
            ("H", -0.6276, -0.6276, 0.6276),
        ],
    },
    "benzene": {
        "casno": 71432,
        "smiles": "c1ccccc1",
        "citation": HERZBERG,
        "points": [
            ("C", 0.0, 1.397, 0.0),
            ("C", 1.2098, 0.6985, 0.0),
            ("C", 1.2098, -0.6985, 0.0),
            ("C", 0.0, -1.397, 0.0),
            ("C", -1.2098, -0.6985, 0.0),
            ("C", -1.2098, 0.6985, 0.0),
            ("H", 0.0, 2.481, 0.0),
            ("H", 2.1486, 1.2405, 0.0),
            ("H", 2.1486, -1.2405, 0.0),
            ("H", 0.0, -2.481, 0.0),
            ("H", -2.1486, -1.2405, 0.0),
            ("H", -2.1486, 1.2405, 0.0),
        ],
    },
    "ethane": {
        "casno": 74840,
        "smiles": "CC",
        "citation": HERZBERG,
        "points": [
            ("C", 0.0, 0.0, 0.768),
            ("C", 0.0, 0.0, -0.768),
            ("H", -1.0192, 0.0, 1.1573),
            ("H", 0.5096, 0.8826, 1.1573),
            ("H", 0.5096, -0.8826, 1.1573),
            ("H", 1.0192, 0.0, -1.1573),
            ("H", -0.5096, -0.8826, -1.1573),
            ("H", -0.5096, 0.8826, -1.1573),
        ],
    },
    "allene": {
        "casno": 463490,
        "smiles": "C=C=C",
        "citation": HERZBERG,
        "points": [
            ("C", 0.0, 0.0, 0.0),
            ("C", 0.0, 0.0, 1.308),
            ("C", 0.0, 0.0, -1.308),
            ("H", 0.0, 0.9327, 1.8662),
            ("H", 0.0, -0.9327, 1.8662),
            ("H", 0.9327, 0.0, -1.8662),
            ("H", -0.9327, 0.0, -1.8662),
        ],
    },
    "h2o2": {
        "casno": 7722841,
        "smiles": "OO",
        "citation": {
            "reference": "1962Red/Ols:1311",
            "text": (
                "R. L. Redington, W. B. Olson, P. C. Cross, Studies of "
                "hydrogen peroxide: the infrared spectrum and the internal "
                "rotation problem, J. Chem. Phys. 36 (1962) 1311-1326."
            ),
            "doi": "10.1063/1.1732733",
        },
        "points": [
            ("O", 0.0, 0.7375, -0.0528),
            ("O", 0.0, -0.7375, -0.0528),
            ("H", 0.819, 0.817, 0.422),
            ("H", -0.819, -0.817, 0.422),
        ],
    },
    "chfclbr": {
        "casno": 593986,
        "smiles": "C(F)(Cl)Br",
        "citation": {
            "reference": "1997Bau/Bei:7558",
            "text": (
                "A. Bauder, A. Beil, D. Luckhaus, F. Muller, M. Quack, "
                "Combined high resolution infrared and microwave study of "
                "bromochlorofluoromethane, J. Chem. Phys. 106 (1997) 7558."
            ),
            "doi": "10.1063/1.473759",
        },
        "points": [
            ("C", -0.5726, 0.4481, 0.4097),
            ("Br", 1.1957, -0.1834, -0.0279),
            ("Cl", -1.8109, -0.6845, -0.0687),
            ("F", -0.7774, 1.6418, -0.2001),
            ("H", -0.6318, 0.5898, 1.4868),
        ],
    },
    "cyclohexane": {
        "casno": 110827,
        "smiles": "C1CCCCC1",
        "citation": {
            "reference": "1998Kuc",
            "text": (
                "K. Kuchitsu (ed.), Structure of Free Polyatomic Molecules - "
                "Basic Data, Springer, Berlin, 1998."
            ),
            "doi": "10.1007/978-3-642-45748-7",
        },
        "points": [
            ("C", 0.0, -1.4588, 0.2313),
            ("C", 1.2633, 0.7294, 0.2313),
            ("C", -1.2633, 0.7294, 0.2313),
            ("C", 0.0, 1.4588, -0.2313),
            ("C", 1.2633, -0.7294, -0.2313),
            ("C", -1.2633, -0.7294, -0.2313),
            ("H", 0.0, -1.5066, 1.3316),
            ("H", 1.3048, 0.7533, 1.3316),
            ("H", -1.3048, 0.7533, 1.3316),
            ("H", 0.0, 1.5066, -1.3316),
            ("H", 1.3048, -0.7533, -1.3316),
            ("H", -1.3048, -0.7533, -1.3316),
            ("H", 0.0, -2.4915, -0.1275),
            ("H", 2.1577, 1.2458, -0.1275),
            ("H", -2.1577, 1.2458, -0.1275),
            ("H", 0.0, 2.4915, 0.1275),
            ("H", 2.1577, -1.2458, 0.1275),
            ("H", -2.1577, -1.2458, 0.1275),
        ],
    },
    "sf6": {
        "casno": 2551624,
        "smiles": "S(F)(F)(F)(F)(F)F",
        "citation": {
            "reference": "1998Kuc",
            "text": (
                "K. Kuchitsu (ed.), Structure of Free Polyatomic Molecules - "
                "Basic Data, Springer, Berlin, 1998."
            ),
            "doi": "10.1007/978-3-642-45748-7",
        },
        "points": [
            ("S", 0.0, 0.0, 0.0),
            ("F", 0.0, 0.0, 1.5607),
            ("F", 0.0, 1.5607, 0.0),
            ("F", 1.5607, 0.0, 0.0),
            ("F", 0.0, -1.5607, 0.0),
            ("F", -1.5607, 0.0, 0.0),
            ("F", 0.0, 0.0, -1.5607),
        ],
    },
}

SMILES = {
    "bdc": "O=C(O)c1ccc(C(=O)O)cc1",
    "btc": "O=C(O)c1cc(C(=O)O)cc(C(=O)O)c1",
    "porphine": "c1cc2cc3ccc(cc4ccc(cc5ccc(cc1[nH]2)[nH]5)[nH]4)[nH]3",
}
ORDER = [
    "water",
    "ammonia",
    "methane",
    "benzene",
    "co2",
    "hcn",
    "sf6",
    "c60",
    "ferrocene",
    "ethane",
    "allene",
    "h2o2",
    "chfclbr",
    "cyclohexane",
    "bdc",
    "btc",
    "porphine",
]
