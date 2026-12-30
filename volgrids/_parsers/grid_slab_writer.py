import numpy as np
from pathlib import Path

import volgrids as vg

# //////////////////////////////////////////////////////////////////////////////
class GridSlabWriter:
    """
    Write a grid of `box` one z-slab at a time, so the whole grid never has to be in memory (smiffer `--chunks`).
    `open()` once, then `write()` every slab (from any process, in any order), then `close()` once with the stats returned by `write()`.
    DX (text) is written by slabs to a temporary raw file (same C order as DX), converted to text in `close()`.
    """
    def __init__(self, path: Path, fmt: "vg.GridFormat", box: "vg.Box", key: str = ""):
        self.path = Path(path)
        self.fmt = fmt
        self.box = box
        self.key = key
        self._offset = 0 # bytes before the data (MRC, CCP4, BIN)
        self._path_raw = self.path.with_name(self.path.name + ".raw") # DX only


    # --------------------------------------------------------------------------
    def open(self) -> None:
        """Create the output file with the full grid shape."""
        import struct
        import gridData as gd

        vg.GridIO.confirm_overwrite(self.path)
        self.path.parent.mkdir(parents = True, exist_ok = True)
        nx, ny, nz = self.box.resolution

        if self.fmt == vg.GridFormat.CMAP:
            with vg.GridIO.cmap_lock(), vg.GridIO._open_cmap(self.path) as parser:
                frame = vg.GridIO._cmap_frame(parser, self.key, self.box)
                framedata = frame.create_dataset(
                    "data_zyx", shape = (nz, ny, nx), dtype = vg.FLOAT_DTYPE,
                    chunks = (1, ny, nx), # one z-plane per HDF5 chunk: slabs never share a compressed chunk
                    compression = "gzip", compression_opts = vg.CFG.out_cmap_compression
                )
                vg.GridIO._cmap_attrs(framedata, "CARRAY")
            return

        if self.fmt in (vg.GridFormat.MRC, vg.GridFormat.CCP4):
            with gd.mrc.mrcfile.new_mmap(self.path, shape = (nz, ny, nx), mrc_mode = 2, overwrite = True) as parser:
                self._offset = parser.data.offset
            return

        if self.fmt == vg.GridFormat.DX:
            with open(self._path_raw, "wb") as file: file.truncate(4 * nx * ny * nz)
            return

        if self.fmt == vg.GridFormat.BIN: # same layout as `vg.GridIO.write_bin`
            with open(self.path, "wb") as file:
                file.write(struct.pack("<3I", nx, ny, nz))
                file.write(struct.pack("<3f", *self.box.deltas))
                file.write(struct.pack("<3f", *self.box.min_coords))
                self._offset = file.tell()
                file.truncate(self._offset + 4 * nx * ny * nz)
            return

        raise ValueError(f"Unknown output format: {self.fmt}.")


    # --------------------------------------------------------------------------
    def write(self, arr: np.ndarray, k0: int) -> tuple[float, float, float, float, int]:
        """Write `arr` (shape `(nx, ny, nz_slab)`) at z-index `k0`. Returns the slab's `(min, max, sum, sumsq, n)` for `close`."""
        import h5py

        arr = arr.astype(np.float32, copy = False)
        k1 = k0 + arr.shape[2]
        nx, ny, nz = self.box.resolution

        if self.fmt == vg.GridFormat.CMAP:
            with vg.GridIO.cmap_lock(), h5py.File(self.path, 'a') as parser:
                parser[f"/Chimera/{self.key}/data_zyx"][k0:k1] = arr.transpose(2,1,0)
        elif self.fmt in (vg.GridFormat.BIN, vg.GridFormat.DX):
            path = self._path_raw if self.fmt == vg.GridFormat.DX else self.path
            out = np.memmap(path, np.float32, 'r+', self._offset, (nx, ny, nz))
            out[:,:,k0:k1] = arr
            out.flush()
        else: # MRC, CCP4
            out = np.memmap(self.path, np.float32, 'r+', self._offset, (nz, ny, nx))
            out[k0:k1] = arr.transpose(2,1,0)
            out.flush()

        return float(arr.min()), float(arr.max()), float(arr.sum(dtype = np.float64)), \
            float(np.square(arr, dtype = np.float64).sum()), arr.size


    # --------------------------------------------------------------------------
    def close(self, stats: list[tuple]) -> None:
        """Finish the header (only MRC/CCP4 need it) or convert the raw DX data to text, `stats` being the values returned by every `write`."""
        import gridData as gd
        if self.fmt == vg.GridFormat.DX:
            grid = vg.Grid(self.box, init_grid = False)
            grid.arr = np.memmap(self._path_raw, np.float32, 'r', shape = tuple(self.box.resolution))
            vg.GridIO.write_dx(self.path, grid)
            del grid
            self._path_raw.unlink()
            return
        if self.fmt not in (vg.GridFormat.MRC, vg.GridFormat.CCP4): return

        mins, maxs, sums, sumsqs, ns = zip(*stats)
        n = sum(ns)
        mean = sum(sums) / n
        with gd.mrc.mrcfile.mmap(self.path, mode = 'r+') as parser:
            parser.voxel_size = list(self.box.deltas)
            parser.header["origin"]['x'] = self.box.min_coords[0] # MRC convention
            parser.header["origin"]['y'] = self.box.min_coords[1]
            parser.header["origin"]['z'] = self.box.min_coords[2]
            if self.fmt == vg.GridFormat.CCP4:
                parser.header["nxstart"] = int(self.box.min_coords[0] / self.box.deltas[0]) # CCP4 convention
                parser.header["nystart"] = int(self.box.min_coords[1] / self.box.deltas[1])
                parser.header["nzstart"] = int(self.box.min_coords[2] / self.box.deltas[2])
            parser.header.dmin = min(mins)
            parser.header.dmax = max(maxs)
            parser.header.dmean = mean
            parser.header.rms = np.sqrt(max(sum(sumsqs) / n - mean**2, 0))


# //////////////////////////////////////////////////////////////////////////////
