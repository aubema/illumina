
#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import argparse
from pathlib import Path

import h5py
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm


def read_layers(filename):
    """
    Read all spatial layers from an Illumina HDF5 file.
    """

    layers = []

    with h5py.File(filename, "r") as f:

        for name in sorted(f["layers"].keys(), key=int):

            dataset = f[f"layers/{name}"]

            layers.append({
                "name": name,
                "data": dataset[:],
                "metadata": dict(dataset.attrs)
            })

    return layers


def get_layer_limits(data):
    """
    Calculate minimum and maximum positive values.
    """

    valid = data[np.isfinite(data) & (data > 0)]

    if valid.size == 0:
        raise ValueError("No positive values available.")

    vmin = np.min(valid)
    vmax = np.max(valid)

    if vmin == vmax:
        vmax = vmin * 1.001

    return vmin, vmax


def plot_layers(layers, output_dir, cmap="viridis"):

    output_dir.mkdir(parents=True, exist_ok=True)

    # -------------------------------------------------
    # Individual layer plots
    # -------------------------------------------------

    for layer in layers:

        name = layer["name"]
        data = layer["data"]
        metadata = layer["metadata"]

        pixel_size = metadata["pixel_size"]

        vmin, vmax = get_layer_limits(data)

        extent = [
            metadata["xmin"],
            metadata["xmax"],
            metadata["ymin"],
            metadata["ymax"]
        ]

        # Mask invalid and non-positive values
        masked_data = np.ma.masked_where(
            ~np.isfinite(data) | (data <= 0),
            data
        )

        fig, ax = plt.subplots(figsize=(8, 7))

        image = ax.imshow(
            masked_data,
            extent=extent,
            origin="upper",
            cmap=cmap,
            norm=LogNorm(vmin=vmin, vmax=vmax),
            interpolation="nearest"
        )

        ax.set_title(
            f"Layer {name} - Pixel size: {pixel_size:.0f} m\n"
            f"Log scale: min={vmin:.4g}, max={vmax:.4g}"
        )

        ax.set_xlabel("UTM Easting (m)")
        ax.set_ylabel("UTM Northing (m)")
        ax.set_aspect("equal")

        fig.colorbar(
            image,
            ax=ax,
            label="Pixel value (log scale)"
        )

        fig.tight_layout()

        output_file = output_dir / f"layer_{name}.png"

        fig.savefig(
            output_file,
            dpi=300,
            bbox_inches="tight"
        )

        plt.close(fig)

        print(
            f"Layer {name}: "
            f"min={vmin:.6g}, max={vmax:.6g}"
        )

        print(f"Saved: {output_file}")

    # -------------------------------------------------
    # Combined figure
    # -------------------------------------------------

    n_layers = len(layers)

    ncols = 2
    nrows = int(np.ceil(n_layers / ncols))

    fig, axes = plt.subplots(
        nrows,
        ncols,
        figsize=(14, 6 * nrows)
    )

    axes = np.array(axes).flatten()

    for ax, layer in zip(axes, layers):

        name = layer["name"]
        data = layer["data"]
        metadata = layer["metadata"]

        pixel_size = metadata["pixel_size"]

        vmin, vmax = get_layer_limits(data)

        extent = [
            metadata["xmin"],
            metadata["xmax"],
            metadata["ymin"],
            metadata["ymax"]
        ]

        masked_data = np.ma.masked_where(
            ~np.isfinite(data) | (data <= 0),
            data
        )

        image = ax.imshow(
            masked_data,
            extent=extent,
            origin="upper",
            cmap=cmap,
            norm=LogNorm(vmin=vmin, vmax=vmax),
            interpolation="nearest"
        )

        ax.set_title(
            f"Layer {name} - {pixel_size:.0f} m/pixel\n"
            f"Min={vmin:.4g}, Max={vmax:.4g}"
        )

        ax.set_xlabel("UTM Easting (m)")
        ax.set_ylabel("UTM Northing (m)")
        ax.set_aspect("equal")

        fig.colorbar(
            image,
            ax=ax,
            label="Pixel value (log scale)"
        )

    for ax in axes[n_layers:]:
        ax.remove()

    fig.suptitle(
        "Illumina - Spatial layers (logarithmic scale)",
        fontsize=14
    )

    fig.tight_layout()

    output_file = output_dir / "all_layers.png"

    fig.savefig(
        output_file,
        dpi=300,
        bbox_inches="tight"
    )

    plt.close(fig)

    print(f"\nSaved combined figure: {output_file}")


def main():

    parser = argparse.ArgumentParser(
        description="Plot Illumina HDF5 layers using logarithmic scales."
    )

    parser.add_argument(
        "filename",
        help="Input HDF5 filename"
    )

    parser.add_argument(
        "-o", "--output",
        default=None,
        help="Output directory"
    )

    parser.add_argument(
        "--cmap",
        default="viridis",
        help="Matplotlib colormap"
    )

    args = parser.parse_args()

    filename = Path(args.filename)

    if not filename.is_file():
        parser.error(f"File not found: {filename}")

    output_dir = (
        Path(args.output)
        if args.output
        else filename.parent / (filename.stem + "_png")
    )

    try:

        print(f"Reading: {filename}")

        layers = read_layers(filename)

        print(f"Number of layers: {len(layers)}")

        plot_layers(
            layers,
            output_dir,
            cmap=args.cmap
        )

        print("\nProcessing completed successfully.")

    except (OSError, KeyError, ValueError) as error:

        print(f"Error: {error}")
        raise SystemExit(1)


if __name__ == "__main__":
    main()

