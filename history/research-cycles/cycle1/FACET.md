# When a thermal onset has to be shared

## A check independent of every liquid parameter

For a fixed pressure and temperature let S(b) denote the minimum Gibbs energy among all-solid assemblages at feed b. Take two interior points b and c on the same full-dimensional planar face, so S(x) = s·x on that face. For small enough f > 0, c = f b + (1−f)d with d still on the face. If equilibrium at b is strictly lower in energy than S(b), use this equilibrium in the amount f, with the rest solid at d. This mixture beats S(c). Reversing b and c proves that they are dry or unstable to melting together. A strict advantage is required. Degenerate coexistence at a crossing alone is inconclusive.

This argument uses extensivity and phase separation. It allows any homogeneous liquid function, any number of liquids, and any nonidealities. Changing the set or energies of available solid phases changes the argument if the shared face disappears. Full dimensionality guarantees the reverse move. A single feasible forward move suffices to transfer a strict instability.

## A concrete pair of feeds

Assume equilibrium heating with a well-defined first temperature above which the all-solid state is strictly disfavored throughout the nearby interval. For LiF–NaF–RbF the nominal readings are 699.15 K at 46.5/6.5/47 (515) and 720.15 K at 45/10/45 (518), in mol%. Suppose that both refer to first melting and both errors have magnitude less than 10.5 K. At 709.65 K the first must have melted at least in part and the second must still be all solid. This is impossible under the inherited solid model. The strongest of the two absolute errors is **at least 10.5 K**. The project’s target requires both strictly below 10 K.

In fact 51.0558% of the second feed could use the first assemblage, leaving 42.0075% as LiRbF₂ and 6.9367% as a Na-rich solid solution in formula-unit mole amounts. All the all-solid constituents lie on the same plane. This transfer concerns phase fractions per mole of salt formula units. It is unrelated to a predicted fraction of liquid or any instrumental threshold.

## Why the same plane applies

Use the adopted pure solids as references. In Li/Na/Rb order, RbF fixes the third potential to zero. The equimolar compound fixes the first to D(T), twice its formation energy per mole of salt. Equilibrium with a Na-rich solid, with Li substitution penalty P = 18895 J/mol, fixes the second to RT ln(1−u), where u = exp[(D−P)/(RT)]. For 0 < u < 0.085 and D < 0 these commitments support all five permitted solid states. The Na-rich solution is convex, pure sodium salt and pure lithium salt lie above the plane, and RbF and LiRbF₂ lie on it.

For fractions x, the solid amounts are

    w_Na-rich = x_Na / (1−u)
    w_LiRbF₂ = 2 (x_Li − u w_Na-rich)
    w_RbF = x_Rb − x_Li + u w_Na-rich.

With the published coefficients implemented in the project, in J/mol and T in K,

    D = −20716 + 408.074 T + .027977 T² − 60.861 T ln T − 14000/T.

The [rational enclosure](results/rational_enclosure.csv) bounds D between −854 and −337 J/mol over 689.15–730.15 K, using an atanh series for ln and positive exponential sums with a geometric remainder. For the four nominal feeds all three amounts stay strictly positive. The exact comparison treats the tabulated coefficients as decimal values. It does not include uncertainty in the adopted Gibbs functions. Thus a first-melting event in that interval is shared across 515, 516, 518 and 522. Study 38 predicts 706.516 K for each.

## How the exclusion can fail

- The strict 10 K windows for 515 and 518 are separated by only 1 K. A 1 K reduction in the separation still gives a 10 K lower bound. A larger differential temperature shift makes this single test inconclusive. The two source widths are unavailable. Do not interpret missing widths as zero experimental error.
- For nominal compositions, raising the LiRbF₂ Gibbs energy by about 295 J/mol salt at 709.65 K makes D reach zero and breaks this particular strict pure-Li inequality. It does not establish feasibility. Check independently supported binary changes. The [scenario table](results/solid_sensitivity.csv) contains sensitivity values only.
- The distance to the nearest edge at 709.65 K is 0.374 and 0.191 mole percentage points of mass transferred between components, respectively. These are total variation distances in normalized **mole fractions**. They are small. Printed rounding, assay or sample history can matter. The bound does not extend automatically to rounded compositions.
- A later arrest, a peritectic, a metastable event, a different intermediate compound, or additional solid states that lower the hull can invalidate this application. The table source alone does not establish the two event assignments. No row was deleted.

[Calculation](common_facet.py) · [Pairwise tests](results/paired_events.csv) · [Direct plane checks](results/facet.csv)
