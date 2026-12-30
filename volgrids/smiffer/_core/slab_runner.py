import numpy as np

import volgrids as vg
import volgrids.smiffer as smf
from volgrids._vendors import freyacli as fy

_RUNNER: "SlabRunner" = None # set before forking the pool, inherited by the workers (so the runner isn't pickled for every task)

# //////////////////////////////////////////////////////////////////////////////
class SlabRunner:
    """
    `--chunks`: split the box into z-slabs and compute every SMIF one slab at a time, writing each slab straight to the output files.
    The full grid is not anymore in memory.
    With `--nproc`, slabs are computed in parallel (single structure only: in trajectory mode the workers already process frames).
    """
    def __init__(self, app: "smf.AppSmiffer", mm: "smf.MoleculeManager"):
        self.mm = mm
        self.box: "vg.Box" = mm.box
        self.nproc = 1 if mm.do_traj else min(app.nproc, app.nchunks)

        bounds = np.linspace(0, self.box.resolution[2], app.nchunks + 1).astype(int)
        self.slabs = [(k0, k1) for k0, k1 in zip(bounds[:-1], bounds[1:]) if k0 < k1]

        ### (kind, smif, trim key) in the same order as `AppSmiffer._process_grids`.
        ### smif is None for "apbs" (interpolated per slab from `self.apbs`) and "trim" (the mask itself is saved)
        self.jobs: "list[tuple[str, smf.Smif|None, str]]" = []
        self.apbs: "vg.Grid" = None
        if vg.CFG.smif_apbs:
            self.apbs = smf.SmifAPBS(mm).load()
            self.jobs.append(("apbs", None, "large"))
        if vg.CFG.smif_hphob: self.jobs.append(("hphob", smf.SmifHydrophobic(mm), "mid"))
        if vg.CFG.smif_hba:   self.jobs.append(("hba",   smf.SmifHBAccepts(mm),   "mid"))
        if vg.CFG.smif_hbd:   self.jobs.append(("hbd",   smf.SmifHBDonors(mm),    "mid"))
        if vg.CFG.smif_stk:   self.jobs.append(("stk",   smf.SmifStacking(mm),    "mid"))
        if vg.CFG.trim_save:
            if mm.do_use_sphere or vg.CFG.trim_occupancy: self.jobs.append(("trim", None, "mid"))
            else: print(fy.Color.red("WARNING: ") + "Trimming mask was requested to be saved, but it is None. Skipping.")
        if vg.CFG.smif_hphil: self.jobs.append(("hphil", smf.SmifHydrophilic(mm), "small"))

        self.writers: "dict[str, vg.GridSlabWriter]" = {}
        for kind, _, _ in self.jobs:
            fmt, key = smf.Smif.get_out_fmt_key(mm, app.keys_out[kind])
            self.writers[kind] = vg.GridSlabWriter(app.paths_out[kind], fmt, self.box, key)


    # --------------------------------------------------------------------------
    def run(self) -> None:
        global _RUNNER
        for writer in self.writers.values(): writer.open()

        if self.nproc == 1:
            stats = [self.run_slab(k0, k1) for k0, k1 in self.slabs]
        else:
            # hope it works correctly this time
            import multiprocessing as mp
            ctx = mp.get_context("fork") # children inherit `_RUNNER` (molecule, SMIFs, APBS grid) without pickling
            vg.MP_CMAP_LOCK = ctx.Lock()
            _RUNNER = self
            try:
                with ctx.Pool(self.nproc) as pool:
                    stats = pool.starmap(SlabRunner._run_slab_worker, self.slabs, chunksize = 1)
            finally:
                vg.MP_CMAP_LOCK = None
                _RUNNER = None

        for kind, writer in self.writers.items():
            writer.close([s[kind] for s in stats])


    # --------------------------------------------------------------------------
    def run_slab(self, k0: int, k1: int) -> dict[str, tuple]:
        """Compute and write every SMIF on the z-indices [k0, k1). Returns the `GridSlabWriter.write` stats per kind."""
        box = self.box.subbox_z(k0, k1)
        trimmer = smf.Trimmer(self.mm, box) # shared by all the SMIFs of this slab, so its masks are cached like in the unchunked run
        grid = vg.Grid(box)

        stats = {}
        for kind, smif, trim_key in self.jobs:
            if kind == "trim":
                trimmer.run_for_saving(trim_key)
                arr = ~trimmer.get_mask().arr # save the points that are NOT trimmed
            else:
                if kind == "apbs":
                    ### same points as `SmifAPBS.populate_grid` on the full box, so slabs match it exactly
                    grid.arr = self.apbs.resample(self.box.min_coords, self.box.max_coords, self.box.resolution, slice(k0, k1))
                    grid.dirty = True
                else:
                    smif.populate_grid(grid)
                trimmer.trim(grid, trim_key)
                arr = grid.arr
            stats[kind] = self.writers[kind].write(arr, k0)
        return stats


    # --------------------------------------------------------------------------
    @staticmethod
    def _run_slab_worker(k0: int, k1: int) -> dict[str, tuple]:
        return _RUNNER.run_slab(k0, k1)


# //////////////////////////////////////////////////////////////////////////////
