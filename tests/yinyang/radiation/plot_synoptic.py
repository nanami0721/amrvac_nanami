"""Plot one CellData field from an AMRVAC synoptic VTI file."""

import argparse
import xml.etree.ElementTree as ET

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def string_metadata(metadata, name):
    data = metadata.find(f"Array[@Name='{name}']")
    if data is None:
        return ""
    return bytes(int(token) for token in data.text.split()).rstrip(b"\0").decode("ascii")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("vti")
    parser.add_argument("field", help="exact CellData name, for example Br, B or pB_nrgf")
    parser.add_argument("-o", "--output", required=True, help="output file, for example synoptic.png")
    parser.add_argument("--vmin", type=float)
    parser.add_argument("--vmax", type=float)
    parser.add_argument("--br-zero", action="store_true", help="overlay the Br = 0 contour from this shell")
    args = parser.parse_args()

    image = ET.parse(args.vti).getroot().find("ImageData")
    if image is None:
        parser.error("expected a VTK ImageData file")
    fields = image.findall("Piece/CellData/DataArray")
    arrays = {array.get("Name"): array for array in fields}
    if args.field not in arrays:
        parser.error(f"field {args.field!r} unavailable. Choose from {', '.join(arrays)}.")

    lo_x, hi_x, lo_y, hi_y, _, _ = map(int, image.get("WholeExtent").split())
    dx, dy, _ = map(float, image.get("Spacing").split())
    x0, y0, _ = map(float, image.get("Origin").split())
    lon_edges = x0 + dx * np.arange(lo_x, hi_x + 1)
    lat_edges = y0 + dy * np.arange(lo_y, hi_y + 1)
    values = np.fromstring(arrays[args.field].text, sep=" ")
    shape = (hi_y - lo_y, hi_x - lo_x)
    if values.size != shape[0] * shape[1]:
        parser.error(f"field size {values.size} does not match image dimensions {shape[::-1]}")
    values = np.ma.masked_invalid(values.reshape(shape))

    metadata = image.find("FieldData")
    unit = string_metadata(metadata, f"units_{args.field}")
    radius = float(metadata.find("DataArray[@Name='radius_Rsun']").text)
    cmap_name = "RdBu_r" if args.field.endswith("_nrgf") or args.field == "Br" else "viridis"
    cmap = plt.colormaps[cmap_name].with_extremes(bad="0.84")
    fig, ax = plt.subplots(figsize=(9.5, 4.6), layout="constrained")
    handle = ax.pcolormesh(
        lon_edges, lat_edges, values, shading="flat", cmap=cmap, vmin=args.vmin, vmax=args.vmax
    )
    if args.br_zero:
        if "Br" not in arrays or min(shape) < 2:
            parser.error("--br-zero needs a shell with Br and at least two cells in each direction")
        br = np.fromstring(arrays["Br"].text, sep=" ").reshape(shape)
        if np.nanmin(br) < 0 < np.nanmax(br):
            # Include periodic neighbors so the neutral line reaches both edges.
            lon = x0 + dx * (np.arange(-1, shape[1] + 1) + 0.5)
            lat = lat_edges[:-1] + 0.5 * dy
            padded = np.pad(br, ((0, 0), (1, 1)), mode="wrap")
            ax.contour(lon, lat, padded, levels=[0], colors="black", linewidths=1.1)
    ax.set(xlabel="Global longitude (deg)", ylabel="Global latitude (deg)", title=f"{radius:g} R☉")
    ax.set_xticks(np.arange(0, 361, 60))
    ax.set_yticks(np.arange(-90, 91, 30))
    ax.set_xlim(lon_edges[[0, -1]])
    ax.set_ylim(lat_edges[[0, -1]])
    fig.colorbar(handle, ax=ax, label=f"{args.field} ({unit})" if unit and unit != "1" else args.field)
    fig.savefig(args.output, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
