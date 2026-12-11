# First-party/Local
import astropy.units as u
import numpy as np
from astropy.table import QTable

from exoscraper.planet import Planet
from exoscraper.query import get_planets


def test_masked_quantity_parameter():
    """Masked QTable quantities remain unit-bearing when initializing a planet."""
    tab = QTable(
        {
            "hostname": ["Example"],
            "pl_letter": ["b"],
            "pl_bmasse": [1.0] * u.earthMass,
            "pl_bmassj": [1.0] * u.jupiterMass,
            "pl_rade": [1.0] * u.earthRad,
            "pl_radj": [1.0] * u.jupiterRad,
            "pl_orbsmax": [0.1] * u.AU,
            "st_mass": [1.0] * u.solMass,
            "pl_orbper": [10.0] * u.day,
            "st_rad": [1.0] * u.solRad,
            "pl_ratdor": [20.0],
            "pl_eqt": [300.0] * u.K,
            "st_teff": [5800.0] * u.K,
            "pl_ratror": [0.01],
            "pl_trandur": [2.0] * u.hour,
            "st_age": [1.0] * u.Gyr,
            "st_age_reflink": [""],
        },
        masked=True,
    )
    tab["st_age"].mask[0] = True

    planet = Planet(tab[0])

    assert isinstance(planet.st_age, u.Quantity)
    assert np.isnan(planet.st_age.value)


def test_planet():
    """Check that a Planet instance can be initialized"""
    tab = get_planets(name="HAT-P-19")
    p = Planet(tab[0])
    p.PlanetParametersTable
    # p.StarParametersTable
    assert isinstance(p.pl_rade, u.Quantity)
    assert hasattr(p.pl_rade, "err1")


def test_distributions():
    """Check that distributions are working in the Planet class"""
    tab = get_planets(name="HAT-P-19")
    p = Planet(tab[0])
    assert len(p.pl_rade.distribution.sample(size=3)) == 3
    assert p.pl_rade.distribution.disttype == "Normal"


# def test_planets():
#     p = Planets("HAT-P-11")
#     p.PlanetsParametersTable
#     p.StarParametersTable
#     assert len(p) == 2
#     assert isinstance(p.pl_rade, list)
