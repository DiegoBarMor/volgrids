import numpy as np

import volgrids as vg

# //////////////////////////////////////////////////////////////////////////////
class Math:
    @staticmethod
    def normalize(vector) -> np.ndarray:
        """
        input:  (3,)
        output: (3,)
        """
        return vector / np.linalg.norm(vector)

    # --------------------------------------------------------------------------
    @staticmethod
    def dot_product(m_vectors, vector) -> np.ndarray:
        """
        input (m_vectors): (xres, yres, zres, 3)
        input (vector):    (3,)
        output:            (xres, yres, zres)
        """
        d = m_vectors[:,:,:,0] * vector[0] + \
            m_vectors[:,:,:,1] * vector[1] + \
            m_vectors[:,:,:,2] * vector[2]
        return d

    # --------------------------------------------------------------------------
    @staticmethod
    def get_norm(m_vectors) -> np.ndarray:
        """
        input:  (xres, yres, zres, 3)
        output: (xres, yres, zres)
        """
        norm = np.sqrt(
            m_vectors[:,:,:,0]**2 + \
            m_vectors[:,:,:,1]**2 + \
            m_vectors[:,:,:,2]**2
        )
        return norm

    # --------------------------------------------------------------------------
    @staticmethod
    def get_angle(m_vectors, vector, in_degrees = True, flag_corrections = '') -> np.ndarray:
        """
        input (m): (xres, yres, zres, 3)
        input (v): (3,)
        output   : (xres, yres, zres)
        """
        RIGHT_ANGLE = np.pi / 2
        SEMICIRCLE  = np.pi
        TO_DEGREES  = 180 / np.pi

        numerator = Math.dot_product(m_vectors, vector)
        denominator = Math.get_norm(m_vectors) * np.linalg.norm(vector)

        mask = denominator == 0
        numerator[mask] = 1
        denominator[mask] = 1

        cos_val = np.clip(numerator / denominator, -1, 1)
        angle = np.arccos(cos_val) # in radians

        if flag_corrections == "stacking":
            angle[angle >= RIGHT_ANGLE] = SEMICIRCLE - angle[angle >= RIGHT_ANGLE]
        elif flag_corrections == "hbonds":
            angle = SEMICIRCLE - angle

        angle[mask] = -RIGHT_ANGLE

        return angle*TO_DEGREES if in_degrees else angle

    # --------------------------------------------------------------------------
    @staticmethod
    def get_projection(m_vectors, vector) -> np.ndarray:
        """
        projection of the m_vectors on the vector
        input (m): (xres, yres, zres, 3)
        input (v): (3,)
        output   : (xres, yres, zres)
        """
        dot_uv = Math.dot_product(m_vectors, vector)
        norm_v = np.linalg.norm(vector)
        return 0 if (norm_v == 0) else dot_uv / norm_v

    # --------------------------------------------------------------------------
    @staticmethod
    def get_projection_height(m_vectors, vector) -> np.ndarray:
        """
        given the projection of the m_vectors on the vector, consider the "height"
        as the distance from the projection to the vector
        input (m): (xres, yres, zres, 3)
        input (v): (3,)
        output   : (xres, yres, zres)
        """

        projection = Math.get_projection(m_vectors, vector)
        norm_mvectors = Math.get_norm(m_vectors)
        height = np.sqrt(norm_mvectors**2 - projection**2)
        return height

    # --------------------------------------------------------------------------
    @staticmethod
    def univariate_gaussian(x, mu, sigma) -> np.ndarray:
        """ input_mat "x" shape: (xsize, ysize, zsize), values: dist """
        u = x - mu
        s = 1 / (sigma ** 2)
        return np.exp(-(1/2) * np.power(u, 2) * s)

    # --------------------------------------------------------------------------
    @staticmethod
    def bivariate_gaussian(x, mu, cov_inv) -> np.ndarray:
        """ input_mat "x" shape: (xsize, ysize, zsize, 2 = (dist, beta)) """
        u = x - mu
        sigma = cov_inv

        ux, uy = u[:,:,:,0], u[:,:,:,1]
        a,b,c,d = sigma[0,0], sigma[0,1], sigma[1,0], sigma[1,1]
        return np.exp(-(1/2) * (ux * (a * ux + b * uy) + uy * (c * ux + d * uy)))

    # --------------------------------------------------------------------------
    @staticmethod
    def interpolate_3d(x0, y0, z0, data_0, new_x, new_y, new_z, max_points = 2**21) -> np.ndarray:
        """
        input:  `new_x, new_y, new_z` as returned by `np.ogrid` (shapes (xres,1,1), (1,yres,1), (1,1,zres))
        output: (xres, yres, zres)
        Evaluated in batches of x-planes (at most ~`max_points` points each) to bound the peak memory.
        """
        from scipy import interpolate

        interp = interpolate.RegularGridInterpolator(
            (x0, y0, z0), data_0, bounds_error = False, fill_value = 0
        )
        xres, yres, zres = new_x.shape[0], new_y.shape[1], new_z.shape[2]
        out = np.empty((xres, yres, zres), dtype = vg.FLOAT_DTYPE)
        step = max(1, max_points // (yres * zres))
        for i in range(0, xres, step):
            out[i:i+step] = interp(np.stack(np.broadcast_arrays(new_x[i:i+step], new_y, new_z), axis = -1))
        return out

    # --------------------------------------------------------------------------
    @staticmethod
    def rotate_3d(coords,
        angle_xy: float, angle_yz: float, angle_xz: float,
        in_degrees: bool = True, reverse = False
    ) -> np.ndarray:
        """the `reverse` flag reverses both the order of the rotations and the signs of the angles,
        so that the same function can be used to rotate back to the original orientation"""
        from scipy import ndimage

        def rot(angle, axes):
            if angle == 0.0: return coords
            return ndimage.rotate( # takes angles in degrees
                coords, angle, axes = axes, reshape = False,
                order = 0, mode = "nearest", prefilter = False
            )

        if not in_degrees:
            angle_xy = np.rad2deg(angle_xy)
            angle_yz = np.rad2deg(angle_yz)
            angle_xz = np.rad2deg(angle_xz)

        if not reverse:
            coords = rot( angle_xy, axes = (0,1))
            coords = rot( angle_yz, axes = (1,2))
            coords = rot( angle_xz, axes = (0,2))
        else:
            coords = rot(-angle_xz, axes = (0,2))
            coords = rot(-angle_yz, axes = (1,2))
            coords = rot(-angle_xy, axes = (0,1))
        return coords

    # --------------------------------------------------------------------------
    @staticmethod
    def get_coords_array(
        resolution: tuple[float, float, float],
        deltas:     tuple[float, float, float],
        min_coords: tuple[float, float, float],
    ) -> np.ndarray:
        """
        input:  resolution (3,)
                deltas (3,)
                min_coords (3,)
        output: coords (xres, yres, zres, 3)
        """
        xres, yres, zres = resolution
        dx, dy, dz = deltas
        x0, y0, z0 = min_coords

        xrange = x0 + np.linspace(0, dx * (xres - 1), xres)
        yrange = y0 + np.linspace(0, dy * (yres - 1), yres)
        zrange = z0 + np.linspace(0, dz * (zres - 1), zres)
        x,y,z = np.meshgrid(xrange, yrange, zrange, indexing = "ij")

        arr = np.empty((xres, yres, zres, 3), dtype = vg.FLOAT_DTYPE)
        arr[:,:,:,0] = x
        arr[:,:,:,1] = y
        arr[:,:,:,2] = z
        return arr


# //////////////////////////////////////////////////////////////////////////////
