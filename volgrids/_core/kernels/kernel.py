import numpy as np

import volgrids as vg

# //////////////////////////////////////////////////////////////////////////////
class Kernel:
    def __init__(self, radius, deltas, dtype, kop: "vg.KOperation" = vg.KOperation.ADD):
        ##### store kernel values
        self.kernel_res: np.ndarray = (np.ceil(radius / deltas) * 2 + 1).astype(int)
        self.deltas: np.ndarray = deltas
        self.arr: np.ndarray = np.zeros(self.kernel_res, dtype = dtype)

        ##### initialize auxiliary kernel of distance values
        coords_no_shift = vg.Grid.init_coords_grid(
            vg.Box((0,0,0), self.kernel_res, self.deltas)
        ).arr
        self.center = np.floor(self.kernel_res / 2) * self.deltas
        self.coords = coords_no_shift - self.center
        self.dists = vg.Math.get_norm(self.coords)

        ##### set operation
        self.operation: callable = vg.KOperation.get_np_operation(kop)


    # --------------------------------------------------------------------------
    def stamp(self, grid: "vg.Grid", center_stamp_at: np.ndarray, multiply_by = None) -> None:
        ##### infer the position where to stamp the kernel at the big grid
        ##### the following numpy arrays are of dimension (3,)
        stamp_orig = center_stamp_at - self.deltas * self.kernel_res / 2
        box = grid.box
        origin = box.min_coords if box.parent is None else box.parent.min_coords # chunks round on the parent's lattice, so they match the full grid exactly
        rel_orig = stamp_orig - origin
        idx_start = np.round(rel_orig / self.deltas).astype(int) - box.idx_offset
        idx_end = idx_start + self.kernel_res

        ##### skip cases where the kernel would be stamped outside the big grid
        if (idx_end < 0).any(): return
        if (idx_start > grid.box.resolution).any(): return

        ##### initialize the grid (g_*) and kernel (k_*) indices
        g_i0, g_j0, g_k0 = idx_start
        g_i1, g_j1, g_k1 = idx_end
        k_i0, k_j0, k_k0 = 0, 0, 0
        k_i1, k_j1, k_k1 = self.kernel_res

        g_rx, g_ry, g_rz = grid.box.resolution
        k_rx, k_ry, k_rz = self.kernel_res

        ##### clamp the indices of both the big grid and the kernel
        g_i0, g_i1, k_i0, k_i1 = self._clamp_indices(g_i0, g_i1, k_i0, k_i1, g_rx, k_rx)
        g_j0, g_j1, k_j0, k_j1 = self._clamp_indices(g_j0, g_j1, k_j0, k_j1, g_ry, k_ry)
        g_k0, g_k1, k_k0, k_k1 = self._clamp_indices(g_k0, g_k1, k_k0, k_k1, g_rz, k_rz)

        ##### stamp the kernel on the big grid
        subkernel = self.arr[k_i0:k_i1, k_j0:k_j1, k_k0:k_k1]
        subgrid   = grid.arr[g_i0:g_i1, g_j0:g_j1, g_k0:g_k1]

        ### multiply_by defaults to None (instead of 1) to avoid problems with bool grids
        scaled_subkernel = subkernel if (multiply_by is None) else multiply_by * subkernel

        grid.arr[g_i0:g_i1, g_j0:g_j1, g_k0:g_k1] = self.operation(subgrid, scaled_subkernel)
        grid.dirty = True


    # ------------------------------------------------------------------------------
    @staticmethod
    def _clamp_indices(g_idx0, g_idx1, k_idx0, k_idx1, g_res, k_res):
        if (g_idx0 < 0) and (g_res <= g_idx1): # kernel would be larger than the big grid
            return 0, g_res, -g_idx0, -g_idx0+g_res

        if g_idx0 < 0: # kernel would start before the big grid
            return 0, g_idx1, k_res-g_idx1, k_idx1

        if g_idx1 >= g_res: # kernel would end after the big grid
            return g_idx0, g_res, k_idx0, g_res-g_idx0

        return g_idx0, g_idx1, k_idx0, k_idx1


# //////////////////////////////////////////////////////////////////////////////
