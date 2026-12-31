"""Pases sobre las estaciones terrenas, a partir de un archivo de resultados."""

import tomllib

from odss.io.results import Results
from odss.models.visibility import GroundStation, Pass, find_passes


def passes_by_station(results: Results) -> dict[str, list[Pass]]:
    """Buscar los pases sobre cada estación del escenario.

    Los tiempos se cuentan en segundos desde el inicio de los resultados.

    Raises
    ------
    ValueError
        Si el escenario no tiene estaciones, o si el tiempo entre salidas es
        demasiado largo.
    """
    tables = tomllib.loads(results.attributes["scenario"]).get("estaciones", [])
    if not tables:
        raise ValueError("El escenario no tiene estaciones terrenas")
    t = results.t - results.t[0]
    r = results.series["EarthFixedState/r_ecef"]
    v = results.series["EarthFixedState/v_ecef"]
    stations = [
        GroundStation.from_degrees(
            table["nombre"],
            table["latitud_deg"],
            table["longitud_deg"],
            table["altura_m"],
            table["elevacion_minima_deg"],
        )
        for table in tables
    ]
    return {station.name: find_passes(t, r, v, station) for station in stations}
