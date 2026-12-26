"""Read full-resolution Imaris channels without HDF5 tile padding."""
import math
import h5py
import numpy as np


def _attr(attrs, key):
    values = np.asarray(attrs[key]).ravel()
    parts = [x.decode("utf-8", errors="replace") if isinstance(x, bytes) else str(x)
             for x in values]
    return "".join(parts).strip("\0 ")


def load_ims(path, channels, timepoint=0, z_step=None):
    if set(channels) != {"TPX2", "Actin", "DNA"} or len(set(channels.values())) != 3:
        raise ValueError("Select three distinct channels for TPX2, Actin and DNA.")
    with h5py.File(path, "r") as f:
        attrs = f["DataSetInfo/Image"].attrs
        shape = tuple(int(_attr(attrs, key)) for key in "ZYX")
        unit = _attr(attrs, "Unit").lower() if "Unit" in attrs else ""
        factors = {"": 1, "um": 1, "µm": 1, "μm": 1, "micron": 1,
                   "micrometer": 1, "nm": .001, "mm": 1000, "m": 1e6}
        if unit not in factors:
            raise ValueError(f"Unsupported IMS unit {unit!r}. Check metadata.")
        if min(shape) < 1:
            raise ValueError(f"Invalid effective shape {shape}.")
        ext = [abs(float(_attr(attrs, f"ExtMax{i}")) - float(_attr(attrs, f"ExtMin{i}")))
               for i in (2, 1, 0)]
        voxel = [extent * factors[unit] / size for extent, size in zip(ext, shape)]
        if z_step is not None:
            voxel[0] = z_step
        if not all(math.isfinite(v) and v > 0 for v in voxel):
            raise ValueError("Invalid calibration. Check extents or supply --z-step in µm.")
        out = dict(voxel=tuple(voxel), channels=channels, timepoint=timepoint,
                   unit=unit or "um (assumed, blank IMS unit)", shape=shape)
        base = f[f"DataSet/ResolutionLevel 0/TimePoint {timepoint}"]
        for name, channel in channels.items():
            data = base[f"Channel {channel}/Data"]
            if data.ndim != 3 or any(n > m for n, m in zip(shape, data.shape)):
                raise ValueError(f"Channel {channel} has shape {data.shape}, expected at least {shape}.")
            if name == "TPX2":
                out["saturation"] = int(np.iinfo(data.dtype).max) if data.dtype.kind == "u" else None
            volume = np.empty(shape, dtype=np.float32)
            data.read_direct(volume, source_sel=tuple(slice(n) for n in shape))
            if data.dtype.kind == "f" and not np.all(np.isfinite(volume)):
                raise ValueError(f"Channel {channel} contains non-finite intensities.")
            out[name] = volume
    return out
