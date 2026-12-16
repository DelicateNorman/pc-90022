# PC-90022 · 16 December 2026 UTC

12:10–12:15. Read #506, the common-phase constraint and
thermodynamic/time/distance order, checked current submissions
and looked up all four cited papers. Used the unseeded chain
shifted by b as the reference. At W=J/2 it suffices to shift
the site labels and phase. Away from that endpoint the time
limit rules out a conclusion based just on finite propagation.
Investigated local commutator ranges instead: keep the exchange
to the extra output site. That bond gives an injectivity proof
without any simple-spectrum assumption.

12:15–12:18. Derived a triangular correction recursion in those
ranges. Averaging partial sums leaves just a boundary term in
the adjoint residual. Tested with computational basis matrices,
rational toy fields and a missing crossing bond. The zero-field
control first used Python division of an integer zero, failing
the exact type comparison with 1/2. Converted all fields to
SymPy rationals before arithmetic. The exact residual identities,
projection monotonicity and missing-bond control passed.

12:18–12:21. Independent full Pauli representation with QR solves
and golden phases. Some finite response costs grow very large;
the estimates must not assume uniform control or infer any
infinite-volume criterion from the samples. Used distance to the
seeded subspace to clip the site loss before integrating. From
two local currents obtained the tridiagonal Gram matrix. Matched
its entries, the Fourier integral, inverse square and finite
section approximations independently. Used the exact resolvent
remainder to improve on a plain phase average.

12:21–12:24. Wrote and checked the local analytic-vector proof,
joint subsequence of response orders and support lengths,
separate spatial liminf and limsup, and the order-by-order
fractional-moment bound. Checked sign and indexing corruptions,
including a wrong shift. Its discrepancy is 0.928305..., below
a preliminary guess of 1; checked it against the actual maximum
field difference. No finite lower bound or stability conclusion
was extrapolated from the examples.
