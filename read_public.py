import requests, xarray as xr

url = "https://s3.zih.tu-dresden.de/erscube:demo/earthcode-hackathon/Amazon/tile_links.txt"
links = requests.get(url, timeout=30).text.split()
print(len(links), "tiles")

ds = xr.open_zarr(links[0], zarr_format=3, consolidated=True)
print(ds)
