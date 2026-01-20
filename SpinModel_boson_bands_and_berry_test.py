import sympy as sp
import numpy as np
from matplotlib.pyplot import subplots as spp
from numpy import linalg as LA
from sympy.physics.matrices import msigma

def bdg(hlsw, kx, ky):
    # Bogoliubov transformation
    # Define sigma_3
    N = 2
    sigma_3 = np.kron(np.diag([1, -1]), np.identity(N))

    global k1
    global k2

    k1 = sp.Symbol("k1", real=True)
    k2 = sp.Symbol("k2", real=True)

    H_pure_num = sp.matrices.dense.matrix2numpy(hlsw.subs([(k1, kx), (k2, ky)])).astype(complex)

    H_BdG = np.matmul(sigma_3, H_pure_num)
    eigval_k,eigvec_k = (LA.eig(H_BdG))

    idx = np.real(eigval_k).argsort()[::-1] #idx is an index that would sort eigval_k in descending order
    eigval_k = eigval_k[idx] #rearrange elements according to idx (a permutation)
    eigvec_k = eigvec_k[:, idx] #rearrange elements according to idx (a permutation)
    return eigval_k, eigvec_k

## The high-sym line comes from the reference: PHYSICAL REVIEW B 97, 180401(R) (2018)
def band_high_sym(hlsw, strg, rsln):
    N = 2
    eng_all = np.empty((0,2*N), float)
    dk = 4 * np.pi / np.sqrt(3) / rsln
    fig, ax = spp(facecolor='0.95')

    # a = 1
    b1 = 4 * np.pi / np.sqrt(3) * np.array([np.sqrt(3)/2, -1/2])
    b2 = 4 * np.pi / np.sqrt(3) * np.array([0, 1])

    # High symmetry points for honeycomb lattice
    Gamma = np.array([0, 0])
    K = 4 * np.pi / 3 * np.array([1/2, np.sqrt(3)/2])
    M = (b1+b2)/2

# Gamma to K
    # step length and number of steps:
    dist_GK = np.sqrt((K[0] - Gamma[0])**2 + (K[1] - Gamma[1])**2)
    n = int(dist_GK / dk)
    k1_init = Gamma[0]
    k2_init = Gamma[1]
    dkx = (K[0] - Gamma[0]) / n
    dky = (K[1] - Gamma[1]) / n

    # denote the high symmetry point
    fig.gca().axvline(x=0, color='b', linestyle='dashed')
    x_ticks = np.array([0])

    i = 0
    while i < n:
        eng, vec = bdg(hlsw, k1_init + i * dkx, k2_init + i * dky)
        eng_all = np.append(eng_all, [eng], axis=0)
        i += 1

# K to M
    # step length and number of steps:
    dist_KM = np.sqrt((M[0] - K[0])**2 + (M[1] - K[1])**2)
    n = int(dist_KM / dk)
    k1_init = K[0]
    k2_init = K[1]
    dkx = (M[0] - K[0]) / n
    dky = (M[1] - K[1]) / n

    # denote the high symmetry point
    fig.gca().axvline(x=eng_all.shape[0], color='b', linestyle='dashed')
    x_ticks = np.append(x_ticks, [eng_all.shape[0]], axis=0)

    i = 0
    while i < n:
        eng, vec = bdg(hlsw, k1_init + i * dkx, k2_init + i * dky)
        eng_all = np.append(eng_all, [eng], axis=0)
        i += 1

# M to Gamma
    # step length and number of steps:
    dist_MG = np.sqrt((Gamma[0] - M[0])**2 + (Gamma[1] - M[1])**2)
    n = int(dist_MG / dk)
    k1_init = M[0]
    k2_init = M[1]
    dkx = (Gamma[0] - M[0]) / n
    dky = (Gamma[1] - M[1]) / n

    # denote the high symmetry point
    fig.gca().axvline(x=eng_all.shape[0], color='b', linestyle='dashed')
    x_ticks = np.append(x_ticks, [eng_all.shape[0]], axis=0)

    i = 0
    while i < n:
        eng, vec = bdg(hlsw, k1_init + i * dkx, k2_init + i * dky)
        eng_all = np.append(eng_all, [eng], axis=0)
        i += 1
    
    # denote the end point
    fig.gca().axvline(x=eng_all.shape[0] - 1, color='b', linestyle='dashed')
    x_ticks = np.append(x_ticks, [eng_all.shape[0] - 1], axis=0)

    num = int(eng_all.size/(2*N))
    x = np.linspace(0, num, num, endpoint=False, retstep=False, dtype=None, axis=0)

    fig.gca().set_title("Band structure along high symmetry points")
    fig.gca().set_xlabel("k")
    fig.gca().set_ylabel("$ε_{nk}\ meV$")
    fig.gca().set_xticks(x_ticks)
    fig.gca().set_xticklabels(['$\Gamma$', 'K', 'M', "$\Gamma$"])

    print(eng_all)
    eng_all = np.reshape(eng_all,(-1,2*N))
    print(np.real(eng_all).max(), np.real(eng_all).min())

    #Plot each band sequentially
    i = 0
    while i < N:
        fig.gca().plot(x, np.real(eng_all[:, i]), color='k')
        i+=1

    fig.gca().set_ybound(lower=None, upper=np.real(eng_all).max()+5.5)
    fig.gca().text(0, np.real(eng_all).max()+3, f"$[J, h, D, \\theta, a, S]$ = [{strg[0]}, {strg[1]}, {strg[2]}, {strg[3]}, {strg[4]}, {strg[5]}]",
                   fontsize=10, bbox={'facecolor': '0.8', 'pad': 2})
    fig.savefig('band.png')

def berry_curv(hlsw, mu, nu, kx, ky):
    sigma_3 = np.diag([1, 1, 1, 1, -1, -1, -1, -1])

    global k1
    global k2

    k1 = sp.Symbol("k1", real=True)
    k2 = sp.Symbol("k2", real=True)

    val_k, vec_k = bdg(hlsw, kx, ky)
    val_k = np.real(val_k)
    vec_k_dag = np.transpose(np.conjugate(vec_k))

    Hlsw_add_strg_dkx = sp.diff(hlsw, k1)
    Hlsw_add_strg_dky = sp.diff(hlsw, k2)

    Hdx_pure_num = sp.matrices.dense.matrix2numpy(Hlsw_add_strg_dkx.subs([(k1,kx),(k2,ky)])).astype(complex)
    Hdy_pure_num = sp.matrices.dense.matrix2numpy(Hlsw_add_strg_dky.subs([(k1,kx),(k2,ky)])).astype(complex)

    mat_x = np.matmul(sigma_3, np.matmul(vec_k_dag, np.matmul(Hdx_pure_num, vec_k)))
    mat_y = np.matmul(sigma_3, np.matmul(vec_k_dag, np.matmul(Hdy_pure_num, vec_k)))

    mat = [mat_x, mat_y]
    # Calculate Berry curvature Ω𝑛𝑘
    n = 0
    mat_Omega_nk = np.array([])

    while n < 4:
        m = 0
        Omega_nk = 0
        while m < 8:
            if n != m:
                Omega_nk = Omega_nk + mat[mu][n, m] * mat[nu][m, n] / np.square(val_k[n] - val_k[m])
            else:
                pass
            m += 1
        mat_Omega_nk = np.append(mat_Omega_nk, Omega_nk)
        n += 1

    return -2*np.imag(mat_Omega_nk)


# The band with index [0] is in fact the band with highest energy!!!
def berry_curv_graph(hlsw,muu,nuu, n, rslnx, rslny):
    x = np.linspace(-np.pi, np.pi, rslnx)
    y = np.linspace(-np.pi, np.pi, rslny)
    x, y = np.meshgrid(x, y)
    ny, nx = np.shape(x)

    z = np.zeros((ny, nx))

    i = 0
    while i < ny:
        j = 0
        while j < nx:
            z[i, j] = z[i, j] + berry_curv(hlsw, muu, nuu, x[i, j], y[i, j])[3-n]
            # print(y[i,j],x[i,j])
            j += 1
        i += 1

    fig, ax = spp(facecolor='0.95')
    pcm = ax.contourf(x, y, z)
    ax.set_title(f"Berry curvature $\Omega$ of the {4-n}th band, $[μ,ν]$=[{muu},{nuu}]")
    ax.set_xlabel("$k_x$")
    ax.set_ylabel("$k_y$")
    fig.colorbar(pcm, ax=ax)

    fig.savefig('afm_berry_curv.png')

def chern(hlsw, muu, nuu, rsln):
    fig, ax = spp(facecolor='0.95')
    N = 0
    bb = 4 * np.pi / np.sqrt(3)
    sum_k = np.array([0, 0, 0, 0])

    # dT = 0.1
    # T_init = 1.5
    # sum_k_varT = np.array([])

    # lower part
    ky_init = -bb / 4
    rsln_y = rsln
    dk = bb / 2 / rsln_y

    i = 0
    while i < rsln_y:
        kyy = ky_init + dk * i
        kx_init = -np.sqrt(3)*bb/4
        rsln_x = np.sqrt(3)*bb/2/dk
        j = 0
        while j < rsln_x:
            kxx = kx_init + dk * j

            # sum over n=1~N
            mat_omega_nk = berry_curv(hlsw, muu, nuu, kxx, kyy)
            sum_k = sum_k + dk*dk * mat_omega_nk
            N+=1
            fig.gca().scatter(kxx,kyy)
            j += 1
        i += 1

        # -------------------------------------------------------

    ax.set_aspect('equal', adjustable='box')
    ax.set_title("1st BZ with Chern number")
    ax.set_xlabel("$k_x$")
    ax.set_ylabel("$k_y$")
    # fig.colorbar(pcm, ax=ax)

    fig.savefig('1BZ_with_chern.png')

    return -sum_k/(2*np.pi), N

def c2(hlsw, kx,ky, T):
    I = sp.I
    rho = sp.Symbol("ρ_{nk}", real=True)

    # complete C2(x) function
    C2 = (1 + rho) * sp.Pow(sp.log((1 + rho) / rho, sp.E), 2) - sp.Pow(sp.log(rho, sp.E), 2) + 2 * (
                np.pi * np.pi / 12 + sp.log(rho, sp.E) * sp.log((rho + 1), sp.E))

    val, vec = bdg(hlsw, kx, ky)
    delta = np.real(val) / (0.0862 * T)

    print(val)
    c2=np.array([])
    rho_null = 1 / (np.exp(delta) - 1)

    i=0
    while i < 4:
        data = C2.subs([(rho, rho_null[i])])
        c2 = np.append(c2, data)
        i+=1

    return c2


def unnormalized_heat_conductivity(hlsw, muu, nuu, T, rsln):
    bb = 4 * np.pi / np.sqrt(3)
    sum_k = np.array([0, 0, 0, 0])
    #of unit cells!
    N = 0

    # dT = 0.1
    # T_init = 1.5
    # sum_k_varT = np.array([])

    ky_init = -bb / 4
    rsln_y = rsln
    dk = bb / 2 / rsln_y

    i = 0
    while i < rsln_y:
        kyy = ky_init + dk * i
        kx_init = -np.sqrt(3) * bb / 4
        rsln_x = np.sqrt(3) * bb / 2 / dk
        j = 0
        while j < rsln_x:
            kxx = kx_init + dk * j
            c2_nk = c2(hlsw,kxx,kyy,T)
            mat_omega_nk = berry_curv(hlsw, muu, nuu, kxx, kyy)
            # data = c2_nk*mat_omega_nk
            print(c2_nk)
            #if np.imag(np.sum(data))!=0:
                #data=0
            #print(f"somehow we have imaginary part at k = ({kxx}),{kyy}")
            # sum over n=1~N
            #sum_k = sum_k + data
            N += 1
            j += 1
        i += 1

        # -------------------------------------------------------

    kappa = -sum_k*T/N
    return kappa, N

def U1k(hlsw,n,kx,ky,rslnx):
    # a = 1
    b1 = 4 * np.pi  # # NOT reciprocal vectors

    # Define sigma_3
    N = 2
    sigma_3 = np.kron(np.diag([1, -1]), np.identity(N))

    # Obtain transformaiton matrix at (kx,ky)
    h_pure_num = sp.matrices.dense.matrix2numpy(hlsw.subs([(k1, kx), (k2, ky)])).astype(complex)
    h_BdG = np.matmul(sigma_3, h_pure_num)
    ## Diagonalize with rearrangement
    eigval_k,eigvec_k = (LA.eigh(h_BdG))
    #idx = np.real(eigval_k).argsort()[::-1] #idx is an index that would sort eigval_k in descending order
    #code# eigval_k = eigval_k[idx] #rearrange elements according to idx (a permutation)
    
    #p = np.zeros((N,N), dtype=int)
    #for i in range(N):
    #    p[idx[i],i] = 1

    # Tk_inv = LA.inv(p) @ LA.inv(eigvec_k) @ p
    Tk_inv = LA.inv(eigvec_k)
    # Tk_conj = np.transpose(np.conjugate(eigvec_k))

    # Obtain transformaiton matrix at (kx+dkx,ky)
    ## rslnx = number of sites along x direction, dkx = 2pi/(a*rslnx), a=1 here.
    h_pure_num = sp.matrices.dense.matrix2numpy(hlsw.subs([(k1, kx+b1/rslnx), (k2, ky)])).astype(complex)
    h_BdG = np.matmul(sigma_3, h_pure_num)
    ## Diagonalize with rearrangement
    eigval_k,eigvec_k = (LA.eigh(h_BdG))
    #code# Tq_dag = sigma_3 @ inv_eigvec_k @ sigma_3
    #idx = np.real(eigval_k).argsort()[::-1] #idx is an index that would sort eigval_k in descending order
    #code# eigval_k = eigval_k[idx] #rearrange elements according to idx (a permutation)
    
    #p = np.zeros((N,N),dtype=int)
    #for i in range(N):
    #    p[idx[i],i] = 1
    
    # Tq = LA.inv(p) @ eigvec_k @ p
    Tq = eigvec_k

    inprod = (Tk_inv @ Tq)[n,n]
    return inprod/LA.norm(inprod)

def U2k(hlsw,n,kx,ky,rslny):
    b2 = 4 * np.pi / np.sqrt(3) #along y axis NOT reciprocal vector

    # Define sigma_3
    N = 2
    sigma_3 = np.kron(np.diag([1, -1]), np.identity(N))
    
    # Obtain transformaiton matrix at (kx,ky)
    h_pure_num = sp.matrices.dense.matrix2numpy(hlsw.subs([(k1, kx), (k2, ky)])).astype(complex)
    h_BdG = np.matmul(sigma_3, h_pure_num)


    ## Diagonalize with rearrangement
    eigval_k,eigvec_k = (LA.eigh(h_BdG))
    #idx = np.real(eigval_k).argsort()[::-1] #idx is an index that would sort eigval_k in descending order
    #code# eigval_k = eigval_k[idx] #rearrange elements according to idx (a permutation)

    #p = np.zeros((N,N),dtype=int)
    #for i in range(N):
    #    p[idx[i],i] = 1
    
    #Tk_inv =LA.inv(p) @ LA.inv(eigvec_k) @ p
    Tk_inv = LA.inv(eigvec_k)
    #Tk_conj = np.transpose(np.conjugate(eigvec_k))

    # Obtain transformaiton matrix at (kx+dkx,ky)
    ## rslnx = number of sites along x direction, dkx = 2pi/(a*rslnx), a=1 here.
    h_pure_num = sp.matrices.dense.matrix2numpy(hlsw.subs([(k1, kx), (k2, ky+b2/rslny)])).astype(complex)
    h_BdG = np.matmul(sigma_3, h_pure_num)

    ## Diagonalize with rearrangement
    eigval_k,eigvec_k = (LA.eigh(h_BdG))
    #code# Tq_dag = sigma_3 @ inv_eigvec_k @ sigma_3
    #idx = np.real(eigval_k).argsort()[::-1] #idx is an index that would sort eigval_k in descending order
    #code# eigval_k = eigval_k[idx] #rearrange elements according to idx (a permutation)

    #p = np.zeros((N,N),dtype=int)
    #for i in range(N):
    #    p[idx[i],i] = 1

    #Tq = LA.inv (p) @ eigvec_k @ p
    Tq = eigvec_k

    inprod = (Tk_inv @ Tq)[n,n]
    return inprod/LA.norm(inprod)

def bcurv(hlsw,n,kx,ky,rslnx,rslny):
    # a = 1
    b1 = 4*np.pi # along x axis
    b2 = 4 * np.pi / np.sqrt(3) #along y axis

    loop = U1k(hlsw,n,kx,ky,rslnx) * U2k(hlsw,n,kx+b1/rslnx,ky,rslny) * np.conj(U1k(hlsw,n,kx,ky+b2/rslny,rslnx)) * np.conj(U2k(hlsw,n,kx,ky,rslny))
    return np.log(loop)
