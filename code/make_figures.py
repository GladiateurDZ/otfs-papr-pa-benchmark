"""Figures for the Physical Communication version of Paper 1, from the v2 MATLAB result files
(Paper1_OTFS_PAPR_benchmark_v2/v3.m, 03-Dec-2026); BER-vs-IBO uses the v3 files (PA on the oversampled signal) and falls back to v2: 5 techniques incl. clipping and filtering (CF)."""
import glob, sys, os
import numpy as np, scipy.io as sio, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
RES = sys.argv[1]; OUT = sys.argv[2]; os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({"font.family": "serif", "font.size": 8, "axes.labelsize": 8, "legend.fontsize": 7,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "lines.linewidth": 1.2,
                     "axes.grid": True, "grid.alpha": 0.35, "grid.linewidth": 0.4})
NAMES = ["Original", "SLM ($U$=16)", "PTS ($V$=4, $W$=4)", "Interleaving ($K$=16)", "CF (CR 6 dB, 4 it.)"]
STY = [dict(color="C0", ls="-"), dict(color="C1", ls="--"), dict(color="C2", ls="-."), dict(color="C3", ls=":"), dict(color="C4", ls="-")]
MK = ["o", "s", "d", "^", "v"]
def load(p, fallback=None):
    f = sorted(glob.glob(os.path.join(RES, "**", p), recursive=True))
    if not f and fallback:
        f = sorted(glob.glob(os.path.join(RES, "**", fallback), recursive=True))
    return sio.loadmat(f[-1], squeeze_me=True, struct_as_record=False)["out"]
c = load("*_v2_CCDF.mat")
fig, ax = plt.subplots(figsize=(3.5, 2.5))
for t in range(5): ax.semilogy(c.th, c.ccdf_os[t], label=NAMES[t], **STY[t])
ax.semilogy(c.th, c.ccdf_ny[0], color="k", ls=":", lw=0.8, label="Original, Nyquist ($L$=1)")
ax.set_xlim(5, 13); ax.set_ylim(1e-4, 1); ax.set_xlabel(r"PAPR$_0$ (dB)"); ax.set_ylabel(r"Pr(PAPR > PAPR$_0$)")
ax.legend(loc="lower left", fontsize=6); fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig_ccdf.pdf")); plt.close(fig)
p2 = load("*_v2_p2_PSD.mat"); p10 = load("*_v2_p10_PSD.mat")
fig, axs = plt.subplots(1, 2, figsize=(7.16, 2.6), sharey=True)
for ax, p, ib, ttl in [(axs[0], p2, 5, "(a) Rapp $p=2$, IBO = 5 dB"), (axs[1], p10, 7, "(b) Rapp $p=10$, IBO = 7 dB")]:
    i = int(np.where(np.atleast_1d(p.ibos) == ib)[0][0])
    for t in range(5): ax.plot(p.fr, p.psd_db[:, t, i], label=f"{NAMES[t]}, ACLR {p.aclr_db[t, i]:.1f} dB", **STY[t])
    ax.plot(p.fr, p.psd_db[:, 0, -1], color="k", lw=0.8, label="Original, linear PA")
    ax.set_xlim(-2, 2); ax.set_ylim(-80, 5); ax.set_xlabel(r"Normalised frequency $f/B$"); ax.set_title(ttl, fontsize=8)
    ax.legend(loc="upper right", fontsize=5.3, framealpha=0.9)
axs[0].set_ylabel("PSD (dB)"); fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig_psd.pdf")); plt.close(fig)
fig, axs = plt.subplots(1, 2, figsize=(7.16, 2.6), sharey=True)
lbl = ["Original, linear PA"] + [n + " + PA" for n in NAMES]
for ax, pat, tt in [(axs[0], "*_v3_p2_IBOsweep_SNR30.mat", "(a) Rapp $p=2$"), (axs[1], "*_v3_p10_IBOsweep_SNR30.mat", "(b) Rapp $p=10$")]:
    s = load(pat, pat.replace("_v3_", "_v2_")); D = 1
    ax.semilogy(s.ibos, s.ber[D, 0, :], "k-o", ms=3, label=lbl[0])
    for t in range(5): ax.semilogy(s.ibos, s.ber[D, t + 1, :], marker=MK[t], ms=3, label=lbl[t + 1], **STY[t])
    for tg in np.atleast_1d(s.targets): ax.axhline(tg, color="gray", ls=":", lw=0.7)
    ax.set_xlabel("IBO (dB)"); ax.set_title(tt, fontsize=8)
axs[0].set_ylabel("BER"); axs[0].legend(loc="upper right", fontsize=6)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig_ber_ibo.pdf")); plt.close(fig)
print("figures written")
