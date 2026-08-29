import numpy as np
rz_inner = np.loadtxt('/home/zml/ssd2T/work/Differentiable_EDGE_Plasma_Modeling/slow_manifold/full_physics/grid_64x30_drifts_C/X_inner.txt')
rz_outer = np.loadtxt('/home/zml/ssd2T/work/Differentiable_EDGE_Plasma_Modeling/slow_manifold/full_physics/grid_64x30_drifts_C/X_outer_new.txt')

# for inboard half of mesh: (same as outboard half)
grd.nplate1 = len(rz_inner[0])

grd.rplate1 = rz_inner[0,:]#[   1.74579000,      1.64520001,    1.40117002 ]

grd.zplate1 = rz_inner[1,:]#[   0.35619998,    0.35520005,    0.35522997 ]

# for outboard half of mesh: (modified baffle/plate)
grd.nplate2 = len(rz_outer[0])

grd.rplate2 = rz_outer[0,:]#[   2.19388008,    2.13232994,    1.78394997 ] 

grd.zplate2 = rz_outer[1,:]#[   0.810224,    0.65418202,    0.44105005  ]
