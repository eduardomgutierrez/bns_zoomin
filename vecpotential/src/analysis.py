# %%
import matplotlib.pyplot as plt
from math import pi
import numpy as np
import sympy
import sympy.abc
from sympy.vector import CoordSys3D, Del
from struct import Struct

import matplotlib as mpl
mpl.rc('image', cmap='jet')


class CartesianGridData:
    """Class representing a single CartesianGrid dump

    Members are:
    * cycle:int           simulation cycle
    * time:float          simulation time
    * center[3]:float     box center
    * extent[3]:float     box extent
    * numpoints[3]:int    number of grid points in each direction
    * is_cheb:bool        Chebyshev grid
    * variables           dictionary with all grid functions
    """

    def __init__(self, fname):
        mdata = Struct("i7f3i?2i")
        with open(fname, "rb") as f:
            # Parse metadata
            blob = f.read(mdata.size)
            ncycle, time, cx, cy, cz, ex, ey, ez, nx, ny, nz, cheb, nout, nstr = (
                mdata.unpack(blob)
            )
            self.cycle = ncycle
            self.time = time
            self.center = (cx, cy, cz)
            self.extent = (ex, ey, ez)
            self.numpoints = (nx, ny, nz)
            self.is_cheb = cheb
            self.variables = {}

            # Read variable names
            blob = f.read(nstr).decode("ascii")
            names = blob.split()
            if len(names) != nout:
                raise IOError(f"Could not read {fname}")

            # Read variables
            for n in names:
                self.variables[n] = (
                    np.fromfile(f, dtype=np.float32, count=np.prod(self.numpoints))
                    .reshape(self.numpoints)
                    .transpose()
                )

    def coords(self, d=None):
        """Returns the coordinates"""
        if d is None:
            return self.coords(0), self.coords(1), self.coords(2)
        if self.is_cheb:
            from math import pi

            return self.center[d] + self.extent[d] * np.cos(
                np.linspace(0, pi, self.numpoints[d])
            )
        else:
            return self.center[d] + self.extent[d] * np.linspace(
                -1, 1, self.numpoints[d]
            )

    def meshgrid(self):
        """Returns a mesh grid with all the coordinates"""
        x, y, z = self.coords()
        return np.meshgrid(x, y, z, indexing="ij")

# %%
R = CoordSys3D("R")
nabla = Del()
A_analytic = R.i*(R.y*R.y*R.z) + R.j*(sympy.sin(R.x)*sympy.exp(R.z)) + R.k*(R.y + 2*R.x*R.z)
B_analytic = nabla.cross(A_analytic).doit()
B_analytic

IX = 6
IY = 6
IZ = 6

# %%
dump = CartesianGridData("../avec.orig.bin")
X, Y, Z = dump.meshgrid()
A_old_y = dump.variables["avec2"]
plt.pcolormesh(X[:,:,IZ], Y[:,:,IZ], A_old_y[:,:,IZ])
plt.colorbar()

# %%
dump = CartesianGridData("../avec.new.bin")
A_new_y = dump.variables["avec2"]
plt.pcolormesh(X[:,0,:], Z[:,0,:], A_new_y[:,0,:], norm='symlog')
plt.colorbar()

print(A_new_y.min(), A_new_y.max())
print(A_new_y)

# %%
plt.plot(A_old_y[:,IY,IZ], label="old")
plt.plot(A_new_y[:,IY,IZ], label="new")
plt.legend()

# %%
dump = CartesianGridData("../bvec.orig.bin")
B_old_z = dump.variables["bvec3"]
plt.pcolormesh(X[:,:,IZ], Y[:,:,IZ], B_old_z[IX,:,:])
plt.colorbar()

# %%
dump = CartesianGridData("../bvec.new.bin")
B_new_z = dump.variables["bvec3"]
plt.pcolormesh(X[:,:,IZ], Y[:,:,IZ], B_new_z[IX,:,:])
plt.colorbar()
print(" Error on B = ", np.max(np.abs(B_new_z - B_old_z)))

# %%
plt.pcolormesh(X[:,:,IZ], Y[:,:,IZ], np.abs(B_old_z[IX,:,:] - B_new_z[IX,:,:]), norm='log')
plt.colorbar()
# %%
