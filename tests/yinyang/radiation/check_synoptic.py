"""Check native synoptic conversion with the radiation fixture's ./amrvac."""

import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np


FIXTURE = Path(__file__).resolve().parent
BASE_PAR = FIXTURE / "amrvac.par"
NLON, NLAT = 36, 18
NVIEWS, NPA = 8, 32
OBSERVER_LAT = -5.56
RADII = (1.75, 2.50)
RSUN_CM = 6.957e10
NE = 1.2e9
PTH = 2.3 * 1e9 * 1.3806e-16 * 1e6
SHELL_REFERENCE = {
    "rho": 1.4 * 1.67262e-24 * 1e9,
    "ne": NE,
    "nH": 1e9,
    "vr": 0.0,
    "vtheta": 0.0,
    "vphi": 0.0,
    "T": 1e6,
    "pth": PTH,
    "eint": 1.5 * PTH,
    "Br": 0.0,
    "Btheta": 0.0,
    "Bphi": 0.0,
    "Bmag": 0.0,
    "beta": np.nan,
    "mass_flux": 0.0,
}


def run(exe, work, name, ranks, overlay=None, *, base=BASE_PAR, expected_error=None):
    args = ["mpirun", "-np", str(ranks), str(exe), "-i", str(base)]
    if overlay is not None:
        par = work / f"{name}.par"
        par.write_text(overlay)
        args.append(str(par))
    log = work / f"{name}.log"
    with log.open("w") as out:
        status = subprocess.run(args, cwd=work, stdout=out, stderr=subprocess.STDOUT, timeout=150)
    if expected_error is None:
        assert status.returncode == 0, f"{name} failed. See {log}."
    else:
        assert status.returncode != 0 and expected_error in log.read_text(), (
            f"{name} did not fail with {expected_error!r}. See {log}."
        )
        assert not list(work.glob(f"{name}_*.vti")), f"{name} wrote a map before validation"


def overlay(name, radii=RADII, *, mode="both", fields=SHELL_REFERENCE, nrgf=True,
            grid=(NLON, NLAT), checkpoint="shell"):
    nlon, nlat = grid
    variables = ",".join(f"'{field}'" for field in fields)
    return f"""&filelist
  convert=T
  autoconvert=F
  firstprocess=F
  convert_type='synoptic_mpi'
  restart_from_file='{checkpoint}_{{patch}}0000.dat'
/
&synopticlist
  map_mode='{mode}'
  map_prefix='{name}_'
  map_radii={','.join(map(str, radii))}
  map_radius_unit='Rsun'
  map_variables={variables}
  map_nlon={nlon}
  map_nlat={nlat}
  map_observer_lat={OBSERVER_LAT}
  map_nviews={NVIEWS}
  map_npa={NPA}
  map_nrgf={ 'T' if nrgf else 'F' }
  map_median_window=0.d0
/
"""


def read_map(path, kind, radius, grid=(NLON, NLAT)):
    nlon, nlat = grid
    image = ET.parse(path).getroot().find("ImageData")
    assert list(map(int, image.get("WholeExtent").split())) == [0, nlon, 0, nlat, 0, 0]
    np.testing.assert_allclose([float(x) for x in image.get("Origin").split()], [0, -90, 0])
    np.testing.assert_allclose([float(x) for x in image.get("Spacing").split()], [360 / nlon, 180 / nlat, 1])
    field_data = image.find("FieldData")
    numeric = {array.get("Name"): float(array.text) for array in field_data.findall("DataArray")}
    text = {
        array.get("Name"): bytes(map(int, array.text.split())).rstrip(b"\0").decode("ascii")
        for array in field_data.findall("Array")
    }
    np.testing.assert_allclose([numeric["radius_code"], numeric["radius_Rsun"]], radius)
    assert numeric["time_code"] == numeric["time_seconds"] == 0
    assert text["map_kind"] == kind and text["source_geometry"] == "yinyang"
    assert text["longitude_units"] == text["latitude_units"] == "degree"

    data = {}
    for array in image.findall("Piece/CellData/DataArray"):
        name = array.get("Name")
        assert array.get("type") == "Float64" and text[f"units_{name}"], name
        data[name] = np.fromstring(array.text, sep=" ").reshape(nlat, nlon)
    return numeric, data


def uniform_thomson(radius):
    """Billings finite-disk kernels integrated through the analytic uniform shell."""
    z, weights = np.polynomial.legendre.leggauss(96)
    outer = np.sqrt(3.0**2 - radius**2)
    inner = np.sqrt(max(0.0, 1.25**2 - radius**2))
    length = outer - inner
    t = inner + 0.5 * (z + 1) * length
    r2 = radius**2 + t**2
    sin_omega = 1 / np.sqrt(r2)
    cos_omega = np.sqrt(1 - sin_omega**2)
    log_term = np.arctanh(sin_omega) * cos_omega**2 / sin_omega
    a = cos_omega * sin_omega**2
    b = (3 * sin_omega**2 - 1 + log_term * (1 + 3 * sin_omega**2)) / 8
    c = 4 / 3 - cos_omega - cos_omega**3 / 3
    d = (5 + sin_omega**2 - log_term * (5 - sin_omega**2)) / 8
    u = 0.63
    polarized = radius**2 / r2 * ((1 - u) * a + u * b)
    total = 2 * ((1 - u) * c + u * d) - polarized
    # The Gaussian transform contributes half the interval. The two shell limbs double it.
    prefactor = 1.24878e-25 / (1 - u / 3) * NE * RSUN_CM * length
    return prefactor * np.array([total @ weights, polarized @ weights])


def check_shell(data):
    assert list(data) == list(SHELL_REFERENCE)
    for field, expected in SHELL_REFERENCE.items():
        if np.isnan(expected):
            assert np.isnan(data[field]).all(), field
        else:
            np.testing.assert_allclose(data[field], expected, rtol=1e-11, atol=0, err_msg=field)


def check_white(metadata, data, radius, *, nrgf=True):
    names = ["B", "pB", "B_nrgf", "pB_nrgf"] if nrgf else ["B", "pB"]
    assert list(data) == names + ["sample_count"]
    assert metadata["nviews"] == NVIEWS and metadata["npa"] == NPA and metadata["nrgf"] == int(nrgf)
    np.testing.assert_allclose(metadata["observer_lat_deg"], OBSERVER_LAT)
    counts = data["sample_count"]
    assert (counts >= 0).all() and np.array_equal(counts, counts.astype(int))
    assert counts.sum() == NVIEWS * NPA
    filled = counts > 0
    assert filled.any() and not filled.all()
    for field in names:
        assert np.isfinite(data[field][filled]).all() and np.isnan(data[field][~filled]).all(), field

    for field, expected in zip(("B", "pB"), uniform_thomson(radius)):
        np.testing.assert_allclose(data[field][filled], expected, rtol=2e-8, atol=0, err_msg=field)
    assert (data["B"][filled] > data["pB"][filled]).all() and (data["pB"][filled] > 0).all()
    if nrgf:
        for field in ("B_nrgf", "pB_nrgf"):
            np.testing.assert_allclose(data[field][filled], 0, atol=1e-7, err_msg=field)


def check_fixed_ct(exe, work):
    # Adapt only the parameter file. The fixture's CT vector potential generates a
    # uniform global z field, and its fixed-grid defaults put half in frozen B1.
    checkpoint = "fixedct_checkpoint"
    base = work / f"{checkpoint}.par"
    config = BASE_PAR.read_text().replace("base_filename='shell'", f"base_filename='{checkpoint}'")
    config = config.replace(
        "typedivbfix='glm'",
        "typedivbfix='ct'\n type_ct='uct_hll'\n boundary_divbfix=6*.false.",
    )
    base.write_text(config)
    run(exe, work, checkpoint, 2, base=base)
    assert "B1 split=T" in (work / f"{checkpoint}.log").read_text()

    radius = 1.52
    grid = (48, 24)
    fields = ("Br", "Btheta", "Bphi", "Bmag")
    options = overlay("fixedct", (radius,), mode="shell", fields=fields, grid=grid, checkpoint=checkpoint)
    run(exe, work, "fixedct", 4, options, base=base)
    assert len(list(work.glob("fixedct_*.vti"))) == 1
    _, data = read_map(work / "fixedct_0000_shell_r001.vti", "shell", radius, grid)
    assert tuple(data) == fields

    nlon, nlat = grid
    latitude = ((np.arange(nlat) + 0.5) * np.pi / nlat - np.pi / 2)[:, None]
    bz = 0.05 * np.sqrt(4 * np.pi * PTH)
    expected = (bz * np.sin(latitude), -bz * np.cos(latitude), 0.0, bz)
    for field, reference in zip(fields, expected):
        np.testing.assert_allclose(
            data[field], np.broadcast_to(reference, (nlat, nlon)),
            rtol=0, atol=0.01 * bz, equal_nan=False, err_msg=field,
        )


def main():
    exe = Path("amrvac").resolve(strict=True)
    work = Path("synoptic-regression").resolve()
    work.mkdir()
    run(exe, work, "checkpoint", 2)

    previous = {}
    for ranks in (2, 4):
        name = f"synoptic{ranks}"
        run(exe, work, name, ranks, overlay(name))
        assert len(list(work.glob(f"{name}_*.vti"))) == 2 * len(RADII)
        for index, radius in enumerate(RADII, 1):
            for kind in ("shell", "whitelight"):
                numeric, data = read_map(work / f"{name}_0000_{kind}_r{index:03}.vti", kind, radius)
                if kind == "shell":
                    check_shell(data)
                else:
                    check_white(numeric, data, radius)
                key = (kind, radius)
                if ranks == 2:
                    previous[key] = data
                else:
                    for field, values in data.items():
                        if field == "sample_count":
                            np.testing.assert_array_equal(values, previous[key][field])
                        else:
                            np.testing.assert_allclose(
                                values, previous[key][field], rtol=1e-10, atol=0, equal_nan=True, err_msg=field
                            )

    radius = 1.125
    run(exe, work, "cavity", 2, overlay("cavity", (radius,), mode="whitelight", nrgf=False))
    assert len(list(work.glob("cavity_*.vti"))) == 1
    numeric, data = read_map(work / "cavity_0000_whitelight_r001.vti", "whitelight", radius)
    check_white(numeric, data, radius, nrgf=False)

    check_fixed_ct(exe, work)

    # Resolve case-insensitive names once and preserve the requested field order.
    run(exe, work, "subset", 2, overlay("subset", RADII, mode="shell", fields=("br", "NE", "t")))
    for index, radius in enumerate(RADII, 1):
        _, data = read_map(work / f"subset_0000_shell_r{index:03}.vti", "shell", radius)
        assert tuple(data) == ("Br", "ne", "T")
        for field, values in data.items():
            np.testing.assert_allclose(values, SHELL_REFERENCE[field], rtol=1e-11)

    run(exe, work, "bad_field", 2, overlay("bad_field", fields=("ne", "unknown")),
        expected_error="invalid map_variables entry")
    run(exe, work, "bad_radius", 2, overlay("bad_radius", (RADII[0], 3.25)),
        expected_error="shell radii must lie inside the radial domain")
    print(f"Synoptic regression passed. Logs and maps are in {work}.")


if __name__ == "__main__":
    main()
