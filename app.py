import time
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import streamlit as st
from scipy.integrate import solve_ivp

st.set_page_config(page_title="Simulasi Farmakokinetik (Stiff ODE)", layout="wide")
st.title("Simulasi Farmakokinetik Obat sebagai Sistem Kaku (Stiff ODE)")
st.caption("Pemodelan dan Simulasi | TA-10 | Parhan Akbar")

st.markdown(
    "Model dua kompartemen: obat di saluran cerna **A** (mg) dan konsentrasi di darah **C** (mg/L).\n\n"
    "$dA/dt=-k_aA$,  $dC/dt=k_aA/V-k_eC$.  Nilai eigen Jacobian: $-k_a$ dan $-k_e$, "
    "jadi rasio kekakuan $=k_a/k_e$."
)

# ---------------- Sidebar ----------------
st.sidebar.header("Parameter Model")
Dose = st.sidebar.slider("Dosis (mg)", 50.0, 1000.0, 500.0, 50.0)
V = st.sidebar.slider("Volume distribusi V (L)", 10.0, 100.0, 40.0, 5.0)
ka = st.sidebar.slider("Laju absorpsi ka (1/jam)", 1.0, 2000.0, 500.0, 1.0)
ke = st.sidebar.slider("Laju eliminasi ke (1/jam)", 0.01, 1.0, 0.05, 0.01)
T = st.sidebar.slider("Durasi simulasi T (jam)", 24, 240, 240, 24)
st.sidebar.header("Metode Eksplisit")
h = st.sidebar.select_slider("Step size h (jam)", options=[0.1, 0.05, 0.02, 0.01, 0.005, 0.002, 0.001], value=0.01)

y0 = [Dose, 0.0]

def system_model(t, y):
    A, C = y
    return [-ka * A, ka * A / V - ke * C]

def analytic(t):
    t = np.asarray(t)
    if abs(ka - ke) < 1e-12:
        return Dose * np.exp(-ka * t), ka * Dose * t / V * np.exp(-ke * t)
    C = ka * Dose / (V * (ka - ke)) * (np.exp(-ke * t) - np.exp(-ka * t))
    return Dose * np.exp(-ka * t), C

def euler(f, y0, T, h):
    n = int(round(T / h)); t = np.linspace(0, n * h, n + 1)
    y = np.zeros((n + 1, 2)); y[0] = y0
    with np.errstate(all="ignore"):
        for i in range(n):
            y[i + 1] = y[i] + h * np.array(f(t[i], y[i]))
    return t, y

def rk4(f, y0, T, h):
    n = int(round(T / h)); t = np.linspace(0, n * h, n + 1)
    y = np.zeros((n + 1, 2)); y[0] = y0
    with np.errstate(all="ignore"):
        for i in range(n):
            k1 = np.array(f(t[i], y[i]))
            k2 = np.array(f(t[i] + h / 2, y[i] + h / 2 * k1))
            k3 = np.array(f(t[i] + h / 2, y[i] + h / 2 * k2))
            k4 = np.array(f(t[i] + h, y[i] + h * k3))
            y[i + 1] = y[i] + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return t, y

def status(y, C_ex):
    if np.isnan(y).any() or np.isinf(y).any() or np.abs(y).max() > 1e6:
        return "Gagal (meledak/NaN)"
    err = np.max(np.abs(y[:, 1] - C_ex))
    return "Berhasil" if err < 0.05 * max(C_ex.max(), 1e-9) else "Tidak akurat"

# ---------------- 1. Analisis kekakuan ----------------
st.header("1. Analisis Kekakuan")
c1, c2, c3, c4 = st.columns(4)
c1.metric("Konstanta waktu cepat", f"{1/ka:.4f} jam")
c2.metric("Konstanta waktu lambat", f"{1/ke:.1f} jam")
c3.metric("Rasio kekakuan", f"{ka/ke:,.0f}")
c4.metric("Batas stabil Euler (2/ka)", f"{2/ka:.4f} jam")
if h > 2 / ka:
    st.warning(f"h = {h} > 2/ka = {2/ka:.4f}. Euler diprediksi tidak stabil.")
else:
    st.success(f"h = {h} <= 2/ka = {2/ka:.4f}. Euler diprediksi stabil, tetapi bisa mahal dan kurang akurat.")

# ---------------- 2. Eksperimen ----------------
n_steps = int(round(T / h))
st.header("2. Eksperimen Metode Eksplisit vs Stiff Solver")
if n_steps > 600_000:
    st.error("Jumlah langkah terlalu besar untuk dijalankan di web. Perbesar h atau perkecil T.")
    st.stop()

rows = []
t0 = time.time(); te, ye = euler(system_model, y0, T, h); dt_e = time.time() - t0
t0 = time.time(); tr, yr = rk4(system_model, y0, T, h); dt_r = time.time() - t0
Ce = analytic(te)[1]; Cr = analytic(tr)[1]
rows.append(["Euler eksplisit", dt_e, 2 * n_steps, status(ye, Ce)])
rows.append(["RK4 manual", dt_r, 4 * n_steps, status(yr, Cr)])

sols = {}
for m in ["RK45", "Radau", "BDF", "LSODA"]:
    t0 = time.time()
    sol = solve_ivp(system_model, [0, T], y0, method=m, rtol=1e-6, atol=1e-9)
    dt = time.time() - t0
    sols[m] = sol
    err = np.max(np.abs(sol.y[1] - analytic(sol.t)[1]))
    rows.append([f"solve_ivp {m}", dt, sol.nfev, "Berhasil" if sol.success and err < 0.05 * max(analytic(sol.t)[1].max(), 1e-9) else "Gagal"])

df = pd.DataFrame(rows, columns=["Metode Solver", "Waktu (detik)", "nfev", "Status"])
df["Waktu (detik)"] = df["Waktu (detik)"].round(4)
st.subheader("Tabel Kinerja")
st.dataframe(df, width="stretch", hide_index=True)

# ---------------- 3. Grafik ----------------
st.header("3. Visualisasi")
ta = np.linspace(0, T, 4000)
g1, g2 = st.columns(2)

with g1:
    st.subheader("Euler / RK4 vs analitik")
    fig, ax = plt.subplots(figsize=(6, 4))
    show = min(len(te), 400)
    ax.plot(te[:show], ye[:show, 1], "r.-", ms=3, label=f"Euler h={h}")
    ax.plot(tr[:show], yr[:show, 1], "m.-", ms=3, label=f"RK4 h={h}")
    tt = np.linspace(0, te[show - 1], 500)
    ax.plot(tt, analytic(tt)[1], "k--", label="Analitik")
    ax.set_yscale("symlog"); ax.set_xlabel("Waktu (jam)"); ax.set_ylabel("C (mg/L)")
    ax.legend(); st.pyplot(fig)

with g2:
    st.subheader("Stiff solver vs analitik")
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(ta, analytic(ta)[1], "k-", lw=3, alpha=0.3, label="Analitik")
    ax.plot(sols["Radau"].t, sols["Radau"].y[1], "g.", ms=4, label="Radau")
    ax.plot(sols["BDF"].t, sols["BDF"].y[1], "b+", ms=4, label="BDF")
    ax.set_xlabel("Waktu (jam)"); ax.set_ylabel("C (mg/L)"); ax.legend(); st.pyplot(fig)

st.subheader("Perbandingan jumlah evaluasi fungsi (nfev)")
fig, ax = plt.subplots(figsize=(8, 3.5))
names = list(sols); vals = [sols[m].nfev for m in names]
ax.bar(names, vals, color=["tab:red", "tab:green", "tab:blue", "tab:orange"])
ax.set_yscale("log"); ax.set_ylabel("nfev (log)")
for i, v in enumerate(vals):
    ax.text(i, v, f"{v:,}", ha="center", va="bottom")
st.pyplot(fig)

st.header("4. Kesimpulan")
st.markdown(
    "- Euler dan RK4 stabil hanya jika $h\\cdot k_a$ berada di dalam *stability region*; di luar itu solusi meledak.\n"
    "- RK45 adaptif tetap berhasil, tetapi terpaksa mengambil langkah sangat kecil sehingga `nfev` besar.\n"
    "- Radau, BDF, dan LSODA memakai Jacobian pada langkah implisit sehingga stabil dengan langkah besar dan `nfev` jauh lebih kecil."
)
