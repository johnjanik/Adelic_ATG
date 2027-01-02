# How might fields and spacetime emerge together?

A discussion alongside [01.Q](README.md). The proposed two-component response below is a hypothesis to test. The existing pulse provides a useful control.

## What an observer could infer

Imagine perturbing a small region of arithmetic records and reading a second region with several independent probes. Vary the delay, the relative displacement and the type of perturbation. The common pattern of possible influence is a candidate for causal geometry. The different ways a disturbance can propagate on that geometry are candidates for fields.

The [regional energy measurements](../regional-current/README.md) supply examples of observables to follow across scales. To obtain a field we would need their suitably rescaled, smeared fluctuations to have consistent limiting correlation functions. A local quantum theory must also account for commuting observables at spacelike separation. A single expectation of a commutator can vanish through cancellation, so that test alone would be too weak.

## A way three dimensions could appear

The [arithmetic quadratic form](long-wave.pdf#page=11) has infinite rank. Every fixed finite collection of prime directions survives after rescaling the speeds. Smaller coefficients at large primes make those directions harder to see. They supply no stable cutoff at three.

Consider instead a crossing of two collective modes. Suppose the inverse response on a fixed two-component space is Hermitian to first order, with positive frequency coefficient normalized to the identity. Let $k$ vary over arithmetic momentum perturbations. Its linear part has the general form

$$
K_1(\omega,k)=(\omega-v(k))I-\sum_{a=1}^3(Bk)_a\,\sigma_a,
\qquad
\det K_1=(\omega-v(k))^2-\lVert Bk\rVert^2 .
$$

Here $v$ is a common drift for the pair and the $\sigma_a$ are Pauli matrices. Three is the real dimension of traceless Hermitian two-by-two matrices. If $B$ has rank three, the splitting sees exactly three independent combinations of prime momenta. In a frame removing the drift, the determinant gives a Lorentzian cone on frequency and the quotient by $\ker B$. The action $K_1\mapsto S K_1 S^\dagger$ for $S\in SL(2,\mathbb C)$ preserves that determinant. This gives a candidate spinor transformation law. The physical response and interactions would have to realize it.

There are two immediate checks.

* The [protected qubit](../valuation-flow/valuation-flow.pdf#page=5) commutes with every pulse shift. In a decomposition by this matrix factor the pulse acts as the identity on the qubit times an operator on the remaining space. The qubit stores information, with zero splitting from this pulse.
* A differentiable positive Hamiltonian restricted to a fixed doublet at zero energy has zero first derivative there. Each vector expectation has a minimum. A signed frequency of a collective oscillation or a crossing about a nonzero reference energy is a better place to look. The [graph Dirac construction](long-wave.pdf#page=16) has two dispersing branches, but its edge direction depends on momentum and the zero modes meet them at the origin. Its full quadratic form cannot equal $B^\top B$ for a three-row $B$.

## From a cone to fields and symmetries

A second probe must recover the same spatial quotient and cone in the same clock units. Directions invisible at linear order could still transport energy on slower scales. Calling them internal requires evidence that they act on states at the same event and respect the spacetime action.

In a flat scaling limit, test translations, boosts, energy positivity and the covariance of the correlation functions. If several fields carry equivalent spacetime representations, transformations on their multiplicities are candidates for internal symmetries. The interactions decide which survive. Gauge redundancy and the charges of physical states require separate tests. Coleman–Mandula constrains symmetries of a suitable interacting scattering theory under its hypotheses. It supplies neither a dimension nor a gauge group. Supersymmetry and conformal invariance are further possibilities under different conditions.

On overlapping regions, compare the inferred frames. Tensor and spinor fields would transform under frame changes, while internal indices would transform under changes of internal basis. A common Lorentzian cone fixes only a conformal class. A physical scale, compatible transport between regions and a dynamical response to stress are further steps toward [gravity](../../../Black_Hole_Information/ward/README.md).

**The first experiment I would try** is to extract the linear response of a second pair of interacting records independently of the first. If a rank-three splitting appears, use it to predict a direction of zero splitting and the propagation speed in a visible direction for the other pair, without refitting its clock. Either failure would challenge the proposed common geometry.
