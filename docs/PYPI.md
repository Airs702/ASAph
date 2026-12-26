# ASAph

Persistent cohomology of Vietoris-Rips filtrations: bars and representative
cocycles from points or from a distance matrix, dense or sparse, modulo any
prime up to 251. Up to dimension 2 everything comes from one pass over the
edges; what that pass does not take goes through a column reduction. Nothing is
approximate, and both ways give the same bars and cocycles, bit for bit.

The name stands for **A**iersi, **S**ichao, **A**ttractor-specific **P**ersistent
**H**omology. The tool was made for the study of attractors in neural activity,
but nothing in it is tied to them: any points and any distance matrix will do.

```bash
pip install asaph
```

```python
import numpy as np
from asaph import ripser

angles = np.random.default_rng(0).uniform(0, 2 * np.pi, 200)
points = np.c_[np.cos(angles), np.sin(angles)]

result = ripser(points, maxdim=2, coeff=47, do_cocycles=True)
result["dgms"][1]        # rows (birth, death) in dimension 1
result["cocycles"][1]    # one array per bar: vertices, then the coefficient
```

`ripser` takes the arguments of the function of that name in ripser.py and
returns a dictionary of the same form.

In 1.1.0, `ripser_batch` computes several inputs at once and returns results
in input order. Here the full circle and a subsample use different dimensions.

```python
from asaph import ripser_batch

full, subsample = ripser_batch(
    [points, points[::2]], workers=2, coeff=47,
    per_matrix=[{"maxdim": 2}, {"maxdim": 1}],
)
```

The batch prepares all inputs up front. For large matrices, use smaller
batches to limit memory use.

On 57 distance matrices of at most 1,200 points, most of them from neural
recordings, a call up to dimension 2 takes 0.042 s on one thread, and 0.050 s
with cocycles. On the same matrices ripser.py takes 58 s, and giotto-ph 6.2 s on
16 threads (medians, December 2026). In the formal timing, PCPH and
ripser-forest take 2.9 and 6.3 times as long as the program of ASAph. On
purely random distances ripser-forest is far ahead.

- [Everything it can do, and its limits](https://github.com/Airs702/ASAph#what-it-can-do)
- [Beside other programs](https://github.com/Airs702/ASAph#beside-other-programs)
- [All timings, also those it loses](https://github.com/Airs702/ASAph/blob/main/benchmarks/README.md)
- [How it works](https://github.com/Airs702/ASAph/blob/main/docs/METHOD.md) and
  [why it is fast](https://github.com/Airs702/ASAph/blob/main/docs/WHY_FAST.md)
- [What has changed](https://github.com/Airs702/ASAph/blob/main/CHANGELOG.md)

Apache 2.0. ASAph comes from [canns-lib](https://github.com/sichaohe/canns-lib),
whose column reduction is a Rust version of
[Ripser](https://github.com/Ripser/ripser); two steps of the pass over the edges
follow [PCPH](https://github.com/Avraaaa/PCPH).
[NOTICE](https://github.com/Airs702/ASAph/blob/main/NOTICE) names all sources.
