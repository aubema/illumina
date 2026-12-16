
#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import sys
import argparse
import h5py


def inspect_hdf5(filename):
    """
    Recursively inspect the structure of an HDF5 file.
    Display groups, datasets, dimensions, data types and attributes.
    """

    print(f"\nFILE: {filename}")
    print("=" * 70)

    with h5py.File(filename, "r") as f:

        # Display root attributes
        print("\n[ROOT]")
        for key, value in f.attrs.items():
            print(f"  Attribute {key}: {value}")

        def explore(name, obj):

            if isinstance(obj, h5py.Group):
                print(f"\n[GROUP] {name}")

            elif isinstance(obj, h5py.Dataset):
                print(f"\n[DATASET] {name}")
                print(f"  Dimensions : {obj.shape}")
                print(f"  Data type  : {obj.dtype}")
                print(f"  Size       : {obj.size}")

            # Display object attributes
            for key, value in obj.attrs.items():
                print(f"  Attribute {key}: {value}")

        # Recursively explore the HDF5 file
        f.visititems(explore)


def main():

    parser = argparse.ArgumentParser(
        description="Inspect the structure of an HDF5 file."
    )

    parser.add_argument(
        "filename",
        help="Path to the HDF5 file to inspect"
    )

    args = parser.parse_args()

    try:
        inspect_hdf5(args.filename)

    except FileNotFoundError:
        print(f"Error: file not found: {args.filename}")
        sys.exit(1)

    except OSError as e:
        print(f"HDF5 read error: {e}")
        sys.exit(1)


if __name__ == "__main__":
    main()
