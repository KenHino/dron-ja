
import numpy as np
import matplotlib.pyplot as plt
from numpy.linalg import svd, solve, slogdet, pinv, cond
import pandas as pd

plt.style.use('grayscale')
plt.rcParams['axes.facecolor'] = 'white'
plt.rcParams['figure.facecolor'] = 'white'

plt.rcParams.update({
    #"text.usetex": True,
    #"font.family": "Helvetica",
    "font.size": 16,
})

def build_pe_image(m=20, n=30, noise=0.0, rng=None):
    if rng is None:
        rng = np.random.default_rng(0)
    yy, xx = np.meshgrid(np.arange(m), np.arange(n), indexing="ij")
    A = (np.sin(yy / (2**(2*xx/np.max(xx)))))
    if noise and noise > 0:
        A = A + noise * rng.standard_normal(A.shape)
    return A

def initial_selection_svd(A, r, rng=None):
    U, s, Vt = svd(A, full_matrices=False)
    col_scores = np.sum((A @ Vt[:r].T)**2, axis=0)
    J = np.argsort(col_scores)[-r:]; J.sort()
    Ac = A[:, J]
    U2, s2, Vt2 = svd(Ac, full_matrices=False)
    row_scores = np.sum((Ac @ Vt2[:r].T)**2, axis=1)
    I = np.argsort(row_scores)[-r:]; I.sort()
    return I, J

def square_maxvol_refine_safe(A, I, J, eps=1e-6, max_iter=120):
    I = I.copy(); J = J.copy()
    for _ in range(max_iter):
        U = A[np.ix_(I, J)]
        try:
            T_row = solve(U.T, A[:, J].T).T
        except Exception:
            X_row, *_ = np.linalg.lstsq(U.T, A[:, J].T, rcond=None)
            T_row = X_row.T
        i_star, k_star = np.unravel_index(np.argmax(np.abs(T_row)), T_row.shape)
        improved = False
        if np.abs(T_row[i_star, k_star]) > 1 + eps and (i_star not in I):
            I[k_star] = i_star; improved = True
        U = A[np.ix_(I, J)]
        try:
            T_col = solve(U, A[I, :])
        except Exception:
            X_col, *_ = np.linalg.lstsq(U, A[I, :], rcond=None)
            T_col = X_col
        k_star2, j_star = np.unravel_index(np.argmax(np.abs(T_col)), T_col.shape)
        if np.abs(T_col[k_star2, j_star]) > 1 + eps and (j_star not in J):
            J[k_star2] = j_star; improved = True
        if not improved:
            break
    return np.sort(I), np.sort(J)

def reconstruct_and_metrics(A, I, J):
    U = A[np.ix_(I, J)]; C = A[:, J]; R = A[I, :]
    try:
        X = solve(U, R)
    except Exception:
        X = pinv(U) @ R
    Ahat = C @ X
    cheb = float(np.max(np.abs(A - Ahat)))
    frob = float(np.linalg.norm(A - Ahat, ord="fro"))
    sign, logabs = slogdet(U)
    absdet = 0.0 if not np.isfinite(logabs) else float(np.exp(logabs))
    return Ahat, frob, cheb, absdet, float(cond(U))

def random_initial_selection(A, r, rng):
    m, n = A.shape
    J = np.sort(rng.choice(n, size=r, replace=False))
    I = np.sort(rng.choice(m, size=r, replace=False))
    return I, J

if __name__ == "__main__":
    rng = np.random.default_rng(1)
    m, n, r = 40, 60, 12    
    A = build_pe_image(m, n, noise=0.0, rng=rng)

    # Single run (PDFs)
    I0, J0 = initial_selection_svd(A, r, rng=rng)
    I, J = square_maxvol_refine_safe(A, I0, J0, eps=1e-6, max_iter=120)
    Ahat, frob_single, cheb_single, absdet_single, condU_single = reconstruct_and_metrics(A, I, J)

    plt.figure(figsize=(5.5, 4.1)); plt.imshow(A)
    for ii in I: plt.axhline(ii+0.5, linewidth=0.8, ls="--", c="orange"); plt.axhline(ii-0.5, linewidth=0.8, ls="--", c="orange")
    for jj in J: plt.axvline(jj+0.5, linewidth=0.8, ls="--", c="lime"); plt.axvline(jj-0.5, linewidth=0.8, ls="--", c="lime")
    plt.title(f"{n}x{m} image"); plt.xticks([]); plt.yticks([])
    plt.tight_layout(); plt.savefig("mci_maxvol_image_with_selected_rows_cols.pdf"); plt.show()

    plt.figure(figsize=(5.5, 4.1)); plt.imshow(Ahat)
    plt.title(f"MCI (r={r})"); plt.xticks([]); plt.yticks([])
    plt.tight_layout(); plt.savefig("mci_maxvol_image_reconstruction.pdf"); plt.show()

    # Multi-seed scatter (color = |det U|, filter < 1e-10)
    num_runs = 56; rng2 = np.random.default_rng(2468)
    recs = []
    for _ in range(num_runs):
        I0_r, J0_r = random_initial_selection(A, r, rng2)
        I_r, J_r = square_maxvol_refine_safe(A, I0_r, J0_r, eps=1e-6, max_iter=120)
        Ahat_r, frob, cheb, absdet, condU = reconstruct_and_metrics(A, I_r, J_r)
        if absdet >= 1e-10:
            recs.append({"frobenius": frob, "chebyshev": cheb, "absdetU": absdet, "condU": condU})
    df = pd.DataFrame(recs)
    x = df["frobenius"].to_numpy(); y = df["chebyshev"].to_numpy(); c = df["absdetU"].to_numpy()
    plt.figure(figsize=(6.4, 4.8)); sc = plt.scatter(x, y, c=c, marker='o', edgecolors='k', linewidths=0.7, s=(1/c *1E+06))
    plt.xlabel(r"$||A - A_{\mathrm{MCI}}||_F$ (Frobenius)")
    plt.ylabel(r"$||A - A_{\mathrm{MCI}}||_∞$ (Chebyshev)")
    cb = plt.colorbar(sc); cb.set_label("|det U| (colour)")
    plt.title("Frobenius vs ∞-norm, colour = |det U|")
    plt.tight_layout(); plt.savefig("mci_maxvol_multiseed_frob_inf_color_detABS.pdf"); plt.show()
