# Code used to remove a background value from the VIIRS-DNB image
# 
# The aim is to be sure that no pixel is interpreted as a sources in natural dark zones
# like desert or ocean. It is recommended to run that script on the original VIIRS-DNB
# tif file and by changing the constante value until the natural dark zones correspond to 
# a radiance of zero.
import sys
import rasterio
import numpy as np
import matplotlib.pyplot as plt


def main():
    # 1. Check command-line arguments
    if len(sys.argv) != 4:
        print("Usage: python remove_background_on_tiff.py <input.tif> <output.tif> <constant>")
        sys.exit(1)

    input_path = sys.argv[1]
    output_path = sys.argv[2]
    try:
        constant = float(sys.argv[3])
    except ValueError:
        print(f"Error: constant '{sys.argv[3]}' must be a number.")
        sys.exit(1)

    # 2. Open the source GeoTIFF for reading
    with rasterio.open(input_path) as src:
        profile = src.profile.copy()
        nodata = src.nodata
        orig_dtype = np.dtype(src.dtypes[0])

        # Read all bands (shape: [bands, height, width])
        image = src.read()

    # 3. Convert to float64 to avoid erroneous negative values (underflow)
    image_calc = image.astype(np.float64) - constant

    # 4. Clip values to the original data type bounds (e.g., 0 to 65535 for 16-bit)
    if np.issubdtype(orig_dtype, np.integer):
        info = np.iinfo(orig_dtype)
        image_calc = np.clip(image_calc, info.min, info.max)

    # 5. Preserve original NoData pixels (if any) without altering them
    if nodata is not None:
        nodata_mask = (image == nodata)
        image_calc[nodata_mask] = nodata

    # 6. Convert back to the original data type and save the GeoTIFF
    final_image = image_calc.astype(orig_dtype)

    with rasterio.open(output_path, "w", **profile) as dst:
        dst.write(final_image)

    print(f"GeoTIFF saved to '{output_path}' (subtracted constant = {constant}).")

    # 7. Display the final image with minimum display value fixed at 0
    fig, ax = plt.subplots(figsize=(8, 6))
    if final_image.shape[0] == 1:
        band = final_image[0].astype(np.float64)
        if nodata is not None:
            band = np.ma.masked_equal(band, nodata)
        im = ax.imshow(band, cmap="viridis", vmin=0)
        plt.colorbar(im, ax=ax, label="Value")
    else:
        # RGB display (first 3 bands normalized from 0 to the 98th percentile for contrast)
        rgb = np.moveaxis(final_image[:3], 0, -1).astype(np.float64)
        if nodata is not None:
            rgb[rgb == nodata] = np.nan
        vmin = 0.0
        vmax = np.nanpercentile(rgb, 98)
        rgb_norm = np.clip((rgb - vmin) / max(vmax - vmin, 1e-12), 0.0, 1.0)
        ax.imshow(rgb_norm)

    ax.set_title(f"{output_path} (background subtracted = {constant})")
    ax.set_xlabel("Columns (X)")
    ax.set_ylabel("Rows (Y)")
    plt.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
