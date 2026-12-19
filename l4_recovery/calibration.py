"""Secondary L4-supervised controls. Never access 2024 moisture in this module."""
from study import np, center, block, down, output, CAL

SOIL = ['clay','sand','bdod']
LAND = SOIL+['elevation','relief','slope','twi']
VI = ['ndvi_mean','amplitude','late_early','year_sd']
KEYS = ['cross_joint','cross_split18','cross_soil','cross_land']


def design(b,c):
    with np.load(b.parent/'local_bias'/f'features_{c}.npz') as f:
        z = center(down(np.stack([f[k] for k in LAND+VI])))
    assert np.isfinite(z).all()
    sm = np.load(b/f'children_2023_{c}.npy')[31:]
    assert sm.shape == (len(CAL),16)
    z1,z2 = z[:len(LAND)],z[len(LAND):]
    reduced = np.vstack((block(z1),z2-block(z2)))
    return dict(cross_joint=z.T,cross_split18=reduced.T,cross_soil=z[:3].T,
                cross_land=z1.T), center(sm).mean(axis=0)


def regression(table, target, data, key):
    donor = table[table.network!=target]
    assert target not in set(donor.network)
    moments,targets = [],[]
    for name,d in donor.groupby('network'):
        assert name != target
        x = np.vstack([data[c][0][key] for c in d.cell])
        y = np.hstack([data[c][1] for c in d.cell])
        moments.append(x.T@x/len(y))
        targets.append(x.T@y/len(y))
    g,h = np.mean(moments,axis=0),np.mean(targets,axis=0)
    keep = np.diag(g)>1e-15
    coef = np.zeros(len(h))
    reg = g+.1*np.diag(np.diag(g))
    coef[keep] = np.linalg.solve(reg[np.ix_(keep,keep)],h[keep])
    return coef


def calibration(b, table):
    data = {c:design(b,c) for c in table.cell}
    out,rows = {},[]
    for net,group in table.groupby('network'):
        altered = {c:(x,np.full(16,np.nan) if c in set(group.cell) else y)
                   for c,(x,y) in data.items()}
        for c in group.cell:
            # Explicit same-location benchmark, kept separate from all geographic fits.
            out[c] = {'history':data[c][1]}
        for key in KEYS:
            coef = regression(table,net,data,key)
            np.testing.assert_array_equal(coef,regression(table,net,altered,key))
            for c in group.cell:
                out[c][key] = np.clip(data[c][0][key]@coef,-.05,.05)
            for name,weight in zip(LAND+VI,coef):
                rows.append(dict(holdout=net,method=key,variable=name,coefficient=weight,
                                 donor_parents=len(table)-len(group),target_mask_check=True))
    output(rows,'coefficients')
    return out
