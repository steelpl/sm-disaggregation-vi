"""Compare the previous seven anchors on identical reference and test dates."""
from concurrent.futures import ThreadPoolExecutor
from panel import (Path, sys, np, pd, panel, get_data, history, offsets, record,
                   cell_groups, signed, seasonal)


def order(values, row):
    # A large 9 km example has 82,818,450 partitions. Bound temporary arrays
    # and count exactly using independent blocks of dates and assignments.
    a, b, c, d = cell_groups(values, row.n1)
    count = len(a)*len(c)
    assert count == row.partitions
    a, b, c, d = (np.ascontiguousarray(z.T) for z in (a, b, c, d))

    def day(t):
        total = 0
        block = max(1, 200000//len(c[t]))
        for start in range(0, len(a[t]), block):
            sl = slice(start, start+block)
            p = signed(a[t, sl, None]-c[t, None, :])
            q = signed(b[t, sl, None]-d[t, None, :])
            total += int((p*q).sum())
        return total

    with ThreadPoolExecutor(4) as pool:
        total = sum(pool.map(day, range(len(values[0]))))
    return .5 + .5*total/(count*len(values[0]))


def main(base):
    data = panel(base, 'matched')
    rows = []
    for key, g in data.groupby('key'):
        assert g.year.nunique() == g.cell.nunique() == 1
        items = list(g.sort_values('km').itertuples())
        assert [t.km for t in items] == [1, 3, 9]
        info = [get_data(base, t, matched=True) for t in items]
        allx, days, y, points = info[-1]
        mask = history(allx, y)
        for t, (x, available, _, members) in zip(items, info):
            assert set(members) <= set(points)
            assert len(days) == t.days and set(days) <= set(available)
            ref = offsets(x, mask)
            assert np.isfinite(ref).all()
            raw = x[:, y, days]
            summer = x[:, y-1:y+1][:, :, days].mean(2)
            old = seasonal(summer, t.n1)
            assert abs(old['replace']-t.replace) < 1.e-12
            row = record(t)
            row.update(nref=ref.shape[1], ref_days=int(mask.sum()),
                       raw_space_daily=order(raw, t),
                       anom_space_daily=order(raw-ref.mean(1, keepdims=True), t))
            rows.append(row)
            print('Completed anchor', key, 'scale', t.km, 'partitions', t.partitions, flush=True)
    frame = pd.DataFrame(rows)
    assert len(frame) == 21 and (frame.groupby('km').days.sum() == 487).all()
    frame.to_csv(base/'nested_private.csv', index=False)
    print('Completed matching across all three scales')


if __name__ == '__main__':
    main(Path(sys.argv[1]))
