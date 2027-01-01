# 02 · Critical spin chains

[All benchmarks](../README.md) · [Ising](ising/README.md) · [XX](xx/README.md)

Can the [arithmetic replica operations](../../atg/replicas/README.md) measure coherence in a block of spins? Prepare two independent copies of the same ground state. For a contiguous block $A$ of $L$ sites, the exact [block swap](https://arxiv.org/abs/1001.2335) measures $P(L)=\mathrm{Tr}(\rho_A^2)$. Use it as the reference and record which operations the arithmetic protocol requires.

Hold the measured spin basis fixed. Apply a diagonal unitary $U$ to one copy with $[U,\rho_A]\ne0$. The classical agreement probability $\sum_s p_s^2$ stays fixed, while the quantum overlap falls by $\|[\rho_A,U]\|_{\mathrm{HS}}^2/2$. Check this change and the unperturbed purity at each block size. Use the two subfolders for model calculations and this directory for the comparison.
