
# -*- coding: utf-8 -*-
#!/usr/bin/env python3

"""
Read Illumina HDF5 files and generate:
- One PNG image for each layer (individual logarithmic scales).
- One composite PNG image with all layers superimposed.

The composite image:
- Uses the spatial coordinates stored in the HDF5 attributes.
- Uses EPSG:32740 coordinates (UTM 40S).
- Divides radiance values by the square of the pixel size.
- Draws layers from the coarsest to the finest resolution.
- Uses a common logarithmic color scale.
"""

import argparse
from pathlib import Path

import h5py
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm


def read_layers(hdf5_file):
    """Read all layers and their spatial metadata."""

    layers = []

    with h5py.File(hdf5_file, "r") as f:

        print("\nHDF5 file:", hdf5_file)

        print("\nRoot attributes:")
        for key, value in f.attrs.items():
            print("  {}: {}".format(key, value))

        layer_names = sorted(
            f["layers"].keys(),
            key=lambda name: int(name)
        )

        for name in layer_names:

            dataset = f["layers"][name]
            data = dataset[:].astype(np.float64)

            attrs = dataset.attrs

            layer = {
                "number": int(name),
                "data": data,
                "pixel_size": float(attrs["pixel_size"]),
                "xmin": float(attrs["xmin"]),
                "xmax": float(attrs["xmax"]),
                "ymin": float(attrs["ymin"]),
                "ymax": float(attrs["ymax"]),
            }

            layers.append(layer)

            print(
                "\nLayer {}:".format(name)
            )
            print("  Shape:       {}".format(data.shape))
            print("  Pixel size:  {} m".format(layer["pixel_size"]))
            print(
                "  X: {:.2f} - {:.2f}".format(
                    layer["xmin"], layer["xmax"]
                )
            )
            print(
                "  Y: {:.2f} - {:.2f}".format(
                    layer["ymin"], layer["ymax"]
                )
            )

    return layers


def get_log_limits(data):
    """Return minimum and maximum positive finite values."""

    valid = data[np.isfinite(data) & (data > 0)]

    if valid.size == 0:
        return None, None

    vmin = float(np.min(valid))
    vmax = float(np.max(valid))

    if vmax <= vmin:
        vmax = vmin * 1.001

    return vmin, vmax


def plot_individual_layers(layers, output_dir, cmap):
    """Generate one PNG image for each layer."""

    for layer in layers:

        number = layer["number"]
        data = layer["data"]

        vmin, vmax = get_log_limits(data)

        if vmin is None:
            print("Layer {} contains no positive values.".format(number))
            continue

        masked_data = np.ma.masked_where(
            (~np.isfinite(data)) | (data <= 0),
            data
        )

        fig, ax = plt.subplots(figsize=(9, 8))

        image = ax.imshow(
            masked_data,
            extent=[
                layer["xmin"],
                layer["xmax"],
                layer["ymin"],
                layer["ymax"]
            ],
            origin="upper",
            aspect="equal",
            cmap=cmap,
            norm=LogNorm(vmin=vmin, vmax=vmax),
            interpolation="nearest"
        )

        ax.set_title("Illumina - Layer {}".format(number))
        ax.set_xlabel("Easting (m) - EPSG:32740")
        ax.set_ylabel("Northing (m) - EPSG:32740")

        fig.colorbar(
            image,
            ax=ax,
            label="Radiance"
        )

        fig.tight_layout()

        output_file = output_dir / "layer_{}.png".format(number)

        fig.savefig(output_file, dpi=300)
        plt.close(fig)

        print("Saved:", output_file)

def plot_composite(layers, output_dir, cmap):
    """
    Generate a composite image covering the full spatial extent
    of all layers.

    Radiance values are divided by pixel_size squared.
    Layers are drawn from coarsest to finest resolution.
    """

    normalized_layers = []
    all_positive_values = []

    print("\nNormalizing radiance values:")

    for layer in layers:

        pixel_size = layer["pixel_size"]

        # Divide radiance by the pixel area.
        normalized_data = layer["data"] / (pixel_size ** 2)

        valid = (
            np.isfinite(normalized_data)
            & (normalized_data > 0)
        )

        positive_values = normalized_data[valid]

        if positive_values.size > 0:
            all_positive_values.append(positive_values)

        normalized_layers.append({
            "number": layer["number"],
            "data": normalized_data,
            "xmin": layer["xmin"],
            "xmax": layer["xmax"],
            "ymin": layer["ymin"],
            "ymax": layer["ymax"],
            "pixel_size": pixel_size
        })

        print(
            "  Layer {}: pixel size = {} m".format(
                layer["number"], pixel_size
            )
        )

    if not all_positive_values:
        raise ValueError(
            "No positive finite values available for the composite."
        )

    # Common logarithmic scale.
    all_positive_values = np.concatenate(all_positive_values)

    vmin = float(np.min(all_positive_values))
    vmax = float(np.max(all_positive_values))

    if vmax <= vmin:
        vmax = vmin * 1.001

    # Calculate the full spatial extent.
    xmin = min(layer["xmin"] for layer in normalized_layers)
    xmax = max(layer["xmax"] for layer in normalized_layers)
    ymin = min(layer["ymin"] for layer in normalized_layers)
    ymax = max(layer["ymax"] for layer in normalized_layers)

    print("\nFull composite extent:")
    print("  X: {:.2f} - {:.2f}".format(xmin, xmax))
    print("  Y: {:.2f} - {:.2f}".format(ymin, ymax))

    # Large figure to display the complete spatial extent.
    fig, ax = plt.subplots(figsize=(14, 14))

    # Draw coarse layers first and fine layers last.
    for layer in sorted(
        normalized_layers,
        key=lambda item: item["pixel_size"],
        reverse=True
    ):

        data = layer["data"]

        masked_data = np.ma.masked_where(
            (~np.isfinite(data)) | (data <= 0),
            data
        )

        ax.imshow(
            masked_data,
            extent=[
                layer["xmin"],
                layer["xmax"],
                layer["ymin"],
                layer["ymax"]
            ],
            origin="upper",
            aspect="equal",
            cmap=cmap,
            norm=LogNorm(vmin=vmin, vmax=vmax),
            interpolation="nearest"
        )

    # Explicitly impose the complete spatial extent.
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymin, ymax)
    ax.set_aspect("equal", adjustable="box")

    ax.set_title(
        "Illumina composite - Layers 0 to 3\n"
        "Radiance / pixel area"
    )

    ax.set_xlabel("Easting (m) - EPSG:32740")
    ax.set_ylabel("Northing (m) - EPSG:32740")

    scalar_map = plt.cm.ScalarMappable(
        norm=LogNorm(vmin=vmin, vmax=vmax),
        cmap=cmap
    )
    scalar_map.set_array([])

    fig.colorbar(
        scalar_map,
        ax=ax,
        label="Radiance / pixel area"
    )

    fig.tight_layout()

    output_file = output_dir / "composite_layers_0_to_3.png"

    fig.savefig(
        output_file,
        dpi=300,
        bbox_inches="tight"
    )

    plt.close(fig)

    print("\nSaved composite:", output_file)

def main():

    parser = argparse.ArgumentParser(
        description="Plot Illumina HDF5 layers and composite."
    )

    parser.add_argument(
        "input_file",
        help="Input HDF5 file"
    )

    parser.add_argument(
        "-o",
        "--output",
        default=None,
        help="Output directory"
    )

    parser.add_argument(
        "--cmap",
        default="inferno",
        help="Matplotlib colormap (default: inferno)"
    )

    args = parser.parse_args()

    input_file = Path(args.input_file)

    if not input_file.exists():
        raise FileNotFoundError(input_file)

    if args.output:
        output_dir = Path(args.output)
    else:
        output_dir = Path(
            input_file.stem + "_png"
        )

    output_dir.mkdir(
        parents=True,
        exist_ok=True
    )

    layers = read_layers(input_file)

    plot_individual_layers(
        layers,
        output_dir,
        args.cmap
    )

    plot_composite(
        layers,
        output_dir,
        args.cmap
    )

    print("\nAll images have been generated.")
    print("Output directory:", output_dir)


if __name__ == "__main__":
    main()

