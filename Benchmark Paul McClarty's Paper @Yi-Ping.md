---
Report Date: 2026-01-06
Progress: Benchmark Chern number for particle-conserving bosonic systems
Collaborator: Yi-Ping
image: Extra/Images/Benchmark Paul McClarty's Paper/band_paraunitary_nonzero_h.png
Decided Next Actions: Hermitian magnon-phonon systems by condensation
Side Problems: particle-hole symmetry of bosonic system, Chern numbers of particles and holes, summation over two BZ of honeycomb latticr
---
## Recap

>**Decided Actions**： Benchmark Paul's paper

>**Problems to be solved**： Chern number for a general bosonic Bogoliubov Hamiltonian, i.e., non-Hermitian Hamiltonian with $B_k\neq 0$
## Progress of the Week

>Type: Numerical
#### A. Introduction
Given a quadratic bosonic Hamiltonian $H_k$ and metric $\sigma_3 = \begin{pmatrix}I & \\ & -I\end{pmatrix}$, diagonalizing their product $\sigma_3H_k$ using transformation matrix $T_k$ gives the eigenmodes of bosons while keeping its algebraic structure $[a_k,a_{k'}^{\dagger}]=\delta_{kk'}$. Suppose that
$$H_k = \begin{pmatrix} A_k & B_k \\ B_k^* & A_k^*\end{pmatrix}, T_k = \begin{pmatrix} U_k & U_k \\ V_k^* & V_k^*\end{pmatrix}.$$
>[!tip] Case 1: $B_k=0$
>When $B_k=0$, $\sigma_3H_k$ is still a Hermitian, which corresponds to the case with **only** particle-conserving interactions. In this scenario, the transformation constraint for bosons $U^{\dagger}U-VV^{\dagger}=I$ becomes $UU^{\dagger}=I$, which suggests the transformation is unitary and the following procedures to examine its band topology look just like those in the fermionic cases.

[Paul's review article](https://www.annualreviews.org/doi/10.1146/annurev-conmatphys-031620-104715) also belongs to this scenario and therefore its Chern number can be easily calculated using the inner products of wave functions $\langle\psi_k|\psi_{k+dk}\rangle$, and the Berry flux at the point $k$ is
$$\sum_{\text{discrete points on the boundary of a small plaquette}}\langle\psi_k|\psi_{k+dk}\rangle.$$
Notice that the ket notation "$\langle\psi|$" means the dagger (complex conjugate + transpose) of bra notation $|\psi\rangle$. For the cases with $B_k\neq 0$, things are a bit different.
>[!tip] Case 2: $B_k\neq 0$
>According to Section II-B of  [R. Shindou's paper](https://link.aps.org/doi/10.1103/PhysRevB.87.174427), the projector which filters the $j^{th}$ volume-mode at $k$ point is
>$$P_j\equiv T_k\Gamma_j\sigma_3T_k^{\dagger}\sigma_3.$$
> Since $T_k$ is a paraunitary transformation and has the property $\sigma_3 T_k\sigma_3 = T_k^{-1}$, the projector $P_j=T_k\Gamma_jT_k^{-1}$, where $\Gamma_j$ only has nozero value 1 at the $j^{th}$ diagonal entry. The trace of a usual projector looks like
> $$\text{Tr}P = \text{Tr}(|\psi\rangle\langle\psi|)=\sum_{i=1}^n[\psi^{\dagger}]_{i1}[\psi]_{1i}=\langle\psi|\psi\rangle.$$
> The meaning of $\text{Tr}P_j$ can be understood in a similar manner
> $$\text{Tr}P_j = \text{Tr}\left[(T_k)_{ij}(\Gamma_{j})_{jk}\delta_{jk}(T_k^{-1})_{kl}\right]= (T_k)_{ij}(\Gamma_{j})_{jj}(T_k^{-1})_{ji} = \sum_i(T_k^{-1})^{(j)}_{ji}(T_k)^{(j)}_{ij}.$$
> In the last equality, the summation symbol is implemented to emphasize that the indices $j$ has only one value corresponding to the nonzero entry of $\Gamma_j$.
> 
> Even though the definition of Berry connection and Berry curvature is shown in Shindou's paper, the discrete formulation of Chern number integration is not. However, it is reasonable to say that the Berry flux of the $j^{th}$ band over a small plaquette is
> $$\sum_{\text{discrete points on the boundary of a small plaquette}}(T_k^{-1})^{(j)}_{ji}(T_{k+dk})^{(j)}_{ij}.$$


|                                     |                          $B_k=0$                          |                                                $B_k\neq 0$                                                 |
| :---------------------------------: | :-------------------------------------------------------: | :--------------------------------------------------------------------------------------------------------: |
|           BdG Hamiltonian           |    $\begin{pmatrix} A_k & 0 \\ 0 & A_k^*\end{pmatrix}$    |                         $\begin{pmatrix} A_k & B_k \\ B_k^* & A_k^*\end{pmatrix}$                          |
|            $\sigma_3H_k$            |   $\begin{pmatrix} A_k & 0 \\ 0 & -A_k^*\end{pmatrix}$    |                        $\begin{pmatrix} A_k & B_k \\ -B_k^* & -A_k^*\end{pmatrix}$                         |
|     $\sigma_3H_k$ is Hermitian?     |                            Yes                            | In general, no. In particular, $B_k$ can be complex due to the anisotropy among different bond directions. |
|             Eigenmodes              | Can be obtained through only the diagonalization of $A_k$ |                          Need to involve the whole space because of nonzero $B_k$                          |
|           Transformation            |                          Unitary                          |                                                Paraunitary                                                 |
| Phase Shift between adjacent points |      $\langle\psi_k^{(j)}\|\psi_{k+dk}^{(j)}\rangle$      |                                $(T_k^{-1})^{(j)}_{ji}(T_{k+dk})^{(j)}_{ij}$                                |

#### B. Results
> **Types:** Numerical

Given a honeycomb lattice with **ferromagnetic order**, the topological magnon Hamiltonian in Paul's paper is
$$H_{magnon} = \sum_k\begin{pmatrix}a^{\dagger}_{kA} & a^{\dagger}_{kB}\end{pmatrix} M(k) \begin{pmatrix}a_{kA}\\ a_{kB}\end{pmatrix}$$
with $M(k) = d^{(0)}1+d_k\cdot\sigma$, and
$$\begin{aligned}
d^{(0)}_{k}&=3JS+h/2,\\
d^{(1)}_{k}&=JS\sum_{\mu = 1,2,3}\cos(k\cdot r_1^{\mu}),\\
d^{(2)}_{k}&=-JS\sum_{\mu = 1,2,3}\sin(k\cdot r_1^{\mu}),\\
d^{(3)}_{k}&=DS\cos\theta\sum_{\mu = 1,2,3}\sin(ik\cdot r_2^{\mu}).\end{aligned}$$
The $d^{(3)}_{k}$ here gives a function $\sim i\sinh$, which makes the diagonal terms an complex value and cannot render real eigenvalues. I conclude that the expression could be wrong or has some typos, but this should not affect our goal to benchmark the topology of this model.
##### I. Chern number in the usual definition

> [!info] Band Structures Obtained through Unitary Transformation
> In this case one can use `numpy.linalg.eigh` to solve eigenmodes and arrange them in ascending order automatically. The numerical Chern number for the gapped bands in ascending order are **1 and -1**, respectively.
> 
> ![320](../Extra/Images/Benchmark%20Paul%20McClarty's%20Paper/band_unitary_dirac.png)![320](../Extra/Images/Benchmark%20Paul%20McClarty's%20Paper/band_unitary.png)
**Left:** Eigenmodes of 2 by 2 matrix $A_k$. **Right:** Eigenmodes of 2 by 2 matrix $A_k$ with $D\neq 0$.

The numerical process for a system of honeycomb lattice has subtleties. To avoid the difficulty of summing over the plaquettes in a hexagonal reciprocal lattice, I chose instead a rectangular Brillouin zone of the same area with a length and width $k_x$ and $k_y$. However, the periodicity is not correct in $x$ direction; I needed to sum over a region twice larger in $x$ direction in order to recover the periodicity, i.e., $H_{k=0}=H_{k=2k_x}$. Since the summation is over two Brillouin zones, the exact values obtained through numerics are **2 and -2**.

---
##### II. Chern number in bosonic definition

> [!info] Band Structures Obtained through Paraunitary Transformation
> Since $\sigma_3H_k$ is also Hermitian in this case, `numpy.linalg.eigh` can still be implemented.
> 
> ![320](../Extra/Images/Benchmark%20Paul%20McClarty's%20Paper/band_paraunitary_dirac.png)![320](../Extra/Images/Benchmark%20Paul%20McClarty's%20Paper/band_paraunitary_nonzero_h.png)
**Left:**  Eigenmodes of 4 by 4 matrix $H_k$ with $h=0$ and $D=0$. **Right:** Eigenmodes of 4 by 4 matrix $H_k$ with nonzero $h$ and $D$. The external field is nonzero in order to make the bands---including the particle-like and the hole-like bands---gapped from each other. The numerical Chern number for the gapped bands in ascending order are **1, -1, 1,** and **-1**, respectively. 

The Brillouin zone area to be summed over is the same as the case in **Part I** since the periodicity is the same. One difference is that the bands needs to be gapped from the zero energy otherwise the Chern number cannot be well defined and the code gives output like `nan+conj`.
#### C. Conclusion
Overall, the topology in Paul's paper is benchmarked. Among these successful results, two important questions arise:

1. In a honeycomb lattice, why should we sum over twice larger area in order to get integer Chern numbers? What information is missed when summing over a rectangular Brillouin zone?
2. I thought the Chern numbers in bosonic definition would look symmetric with respect to the zero energy, i.e., I thought the Chern numbers in ascending order would be **1,-1, -1, 1**. It seems that Chern number is odd under particle-hole symmetry, but what does it even mean? 

Calculation-wise, we still need to be careful in our current project, where $\sigma_3H_k$ is not Hermitian and hence `numpy.linalg.eigh` is no longer applicable. Besides, the success of implementing bosonic phase shift $(T_k^{-1})^{(j)}_{ji}(T_{k+dk})^{(j)}_{ij}$ in Paul's review paper is not surprising since it is automatically simplified to be $\langle\psi_k|\psi_{k+dk}\rangle$, i.e., $T_k^{-1} = T_K^{\dagger}$. but things will not be so easy in our current project.

#### D. Next Steps

1. Use `numpy.linalg.eig` and permutation matrix to arrange eigenvectors in ascending order. If it works correctly, we should get the same Chern numbers **1, -1, 1,** and **-1**. 

2. I might get confused in Step 2. Even though the Chern theorem is mathematically proved in Shindou's paper, I have no clear idea how the numerics of $\sum_{\text{points}}(T_k^{-1})^{(j)}_{ji}(T_{k+dk})^{(j)}_{ij}$ would look like. Perhaps I need a paper that I could benchmark first, making sure my code is correct, then implementing it to our current project.