"""Constantes físicas y geodésicas en unidades SI.

Cada constante indica su fuente. Las especificaciones, sección 4.4, contienen
la misma tabla.
"""

from typing import Final

MU_EARTH: Final = 3.986004418e14
"""Parámetro gravitacional terrestre [m³/s²]. WGS84."""

R_EARTH: Final = 6_378_137.0
"""Radio ecuatorial terrestre [m]. WGS84."""

FLATTENING: Final = 1.0 / 298.257223563
"""Achatamiento del elipsoide terrestre [-]. WGS84."""

J2: Final = 1.08262617385e-3
"""Segundo armónico zonal [-]. EGM2008 sin marea: ``-sqrt(5) * C20``."""

OMEGA_EARTH: Final = 7.2921150e-5
"""Velocidad angular nominal de la Tierra [rad/s]. IERS 2010."""

MU_SUN: Final = 1.3271244004127942e20
"""Parámetro gravitatorio del Sol [m³/s²]. JPL DE440."""

MU_MOON: Final = 4.9028001184575496e12
"""Parámetro gravitatorio de la Luna [m³/s²]. JPL DE440."""

AU: Final = 149_597_870_700.0
"""Unidad astronómica [m]. Resolución IAU 2012 B2."""

C_LIGHT: Final = 299_792_458.0
"""Velocidad de la luz en el vacío [m/s]. SI, exacta."""

K_BOLTZMANN: Final = 1.380649e-23
"""Constante de Boltzmann [J/K]. SI, exacta."""

SIGMA_SB: Final = 5.670374419e-8
"""Constante de Stefan-Boltzmann [W/(m²·K⁴)]. CODATA 2018."""

MU_0: Final = 1.25663706127e-6
"""Permeabilidad magnética del vacío [N/A²]. CODATA 2022."""

SOLAR_IRRADIANCE: Final = 1361.0
"""Irradiancia solar total a 1 UA [W/m²]. Resolución IAU 2015 B3."""

P_SUN: Final = SOLAR_IRRADIANCE / C_LIGHT
"""Presión de radiación solar a 1 UA [N/m²]."""

EARTH_DIPOLE: Final = (-1410.3e-9, 4545.5e-9, -29350.0e-9)
"""Dipolo magnético terrestre en ITRF, ``(g11, h11, g10)`` [T]. IGRF-14, época 2025.

Equivale a un momento de 7.690e22 A·m² que apunta al polo sur geomagnético.
"""

R_GEOMAGNETIC: Final = 6_371_200.0
"""Radio de referencia de los coeficientes geomagnéticos [m]. IGRF."""

EARTH_ALBEDO: Final = 0.29
"""Fracción de la luz solar que refleja la Tierra, promedio global [-].

Stephens et al. (2015), *Reviews of Geophysics*.
"""

EARTH_INFRARED: Final = 239.7
"""Radiación infrarroja que emite la Tierra, promedio global [W/m²].

Stephens et al. (2012), *Nature Geoscience*. Equivale a un cuerpo negro a 255 K.
"""
