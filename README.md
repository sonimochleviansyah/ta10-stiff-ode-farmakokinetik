<div align="center">

# Simulasi Farmakokinetik Obat sebagai Sistem Kaku (Stiff ODE)

**Absorpsi cepat, eliminasi lambat: kenapa Euler & RK4 meledak, dan bagaimana Radau/BDF menyelamatkannya.**

![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)
![SciPy](https://img.shields.io/badge/SciPy-solve__ivp-8CAAE6?logo=scipy&logoColor=white)
![Streamlit](https://img.shields.io/badge/Streamlit-App-FF4B4B?logo=streamlit&logoColor=white)
![Jupyter](https://img.shields.io/badge/Jupyter-Notebook-F37626?logo=jupyter&logoColor=white)

[ Demo Aplikasi](https://ta10-stiff-ode-farmakokinetik-appy7cmyarbqvkyaz4eahk.streamlit.app/)

</div>

---

## Tentang Proyek

Proyek ini adalah **Tugas Akhir 10 (TA-10)** mata kuliah **Pemodelan dan Simulasi** (Modul 11: _Stiff ODE Solvers_).

Tujuannya membuktikan secara empiris bahwa metode eksplisit biasa (Euler dan RK4) **gagal** pada persamaan diferensial kaku, sedangkan _stiff solver_ implisit (Radau, BDF, LSODA) menyelesaikannya dengan cepat dan akurat.

|                    |                                       |
| ------------------ | ------------------------------------- |
| **Nama**           | Soni Moch Leviansyah                  |
| **NIM**            | _301240030_                           |
| **Mata Kuliah**    | Pemodelan dan Simulasi                |
| **Dosen Pengampu** | Mohammad Bayu Anggara, S.Kom., M.Kom. |
| **Semester**       | 5                                     |
| **Sifat Tugas**    | Individu                              |

---

## Studi Kasus: Farmakokinetik Obat Oral

Obat yang diminum **terserap sangat cepat** di saluran cerna (hitungan menit), tetapi **dibuang tubuh sangat lambat** (hitungan jam). Dua proses dengan skala waktu yang berbeda jauh inilah yang membuat sistem menjadi _kaku_.

### Model dua kompartemen

$$\frac{dA}{dt} = -k_a A \qquad\qquad \frac{dC}{dt} = \frac{k_a A}{V} - k_e C$$

| Simbol | Arti                         | Nilai     |
| ------ | ---------------------------- | --------- |
| $A$    | Jumlah obat di saluran cerna | mg        |
| $C$    | Konsentrasi obat di darah    | mg/L      |
| $k_a$  | Laju absorpsi                | 500 /jam  |
| $k_e$  | Laju eliminasi               | 0,05 /jam |
| $V$    | Volume distribusi            | 40 L      |
| Dosis  | Dosis awal ($A_0$)           | 500 mg    |

> Parameter di atas adalah nilai ilustrasi yang sengaja dipilih agar sistem kaku.

### Analisis kekakuan

Matriks Jacobian sistem:

$$J = \begin{bmatrix} -k_a & 0 \\ k_a/V & -k_e \end{bmatrix}, \qquad \lambda_1 = -500,\quad \lambda_2 = -0{,}05$$

- Konstanta waktu cepat: **0,002 jam** (sekitar 7 detik)
- Konstanta waktu lambat: **20 jam**
- **Rasio kekakuan = 10.000**

Solusi analitiknya tersedia, sehingga akurasi semua metode bisa diukur langsung:

$$C(t) = \frac{k_a D}{V(k_a - k_e)}\left(e^{-k_e t} - e^{-k_a t}\right)$$

---

## Kenapa Euler dan RK4 Meledak?

Untuk komponen cepat, Euler eksplisit mengalikan galat dengan faktor $|1 - k_a h|$ pada setiap langkah.

Dengan $h = 0{,}01$ dan $k_a = 500$:

$$|1 - 500 \times 0{,}01| = |1 - 5| = 4 > 1 \;\Rightarrow\; \text{galat naik 4× tiap langkah}$$

| Metode          | Batas stabil                 | Dipakai      | Hasil   |
| --------------- | ---------------------------- | ------------ | ------- |
| Euler eksplisit | $h < 2/k_a = 0{,}0040$       | $h = 0{,}01$ | Meledak |
| RK4 eksplisit   | $h < 2{,}785/k_a = 0{,}0056$ | $h = 0{,}01$ | Meledak |

Titik $h\lambda = -5$ berada **di luar _stability region_** kedua metode. Padahal komponen cepat $e^{-500t}$ sudah hilang dalam hitungan detik, tetapi tetap memaksa langkah sangat kecil sepanjang simulasi.

---

## Hasil Eksperimen

Simulasi 240 jam, toleransi `rtol=1e-6`, `atol=1e-9`.

| Metode Solver               | Waktu (detik) |    nfev | Status                                             |
| --------------------------- | ------------: | ------: | -------------------------------------------------- |
| Euler eksplisit (h = 0,01)  |          0,06 |  48.000 | ❌ Gagal (meledak)                                 |
| RK4 manual (h = 0,01)       |          0,29 |  96.000 | ❌ Gagal (meledak)                                 |
| Euler eksplisit (h = 0,001) |          0,52 | 480.000 | ⚠️ Stabil tapi tidak akurat (galat maks 1,47 mg/L) |
| `solve_ivp` **RK45**        |          1,22 | 254.150 | ✅ Berhasil (boros)                                |
| `solve_ivp` **Radau**       |          0,09 |   1.929 | ✅ Berhasil                                        |
| `solve_ivp` **BDF**         |          0,03 |     796 | ✅ Berhasil                                        |
| `solve_ivp` **LSODA**       |         0,002 |     489 | ✅ Berhasil                                        |

> Waktu komputasi dapat sedikit berbeda di komputer lain, tetapi urutan dan selisih `nfev` tetap sama.

**Kesimpulan utama:** stiff solver implisit membutuhkan evaluasi fungsi **sekitar 130 hingga 520 kali lebih sedikit** daripada RK45.

![Perbandingan hasil simulasi](assets/perbandingan.png)

---

## Kenapa Solver Implisit Lebih Efisien?

Metode implisit (Radau, BDF) menghitung kemiringan di titik **masa depan**, misalnya Backward Euler:

$$y_{n+1} = y_n + h\, f(t_{n+1}, y_{n+1})$$

Persamaan ini diselesaikan di tiap langkah dengan iterasi Newton yang memakai **matriks Jacobian** $J = \partial f / \partial y$. Biaya per langkah memang lebih besar, tetapi metode ini **stabil untuk langkah yang besar** (_A-stable_), sehingga total langkahnya jauh lebih sedikit. LSODA bahkan otomatis berpindah antara metode Adams (saat kurva mulus) dan BDF (saat kaku).

---

## Struktur Repositori

```
.
├── app.py                              # Aplikasi web Streamlit
├── requirements.txt                    # Dependensi Python
├── TA10_Farmakokinetik_StiffODE.ipynb  # Notebook eksperimen lengkap
├── assets/
│   └── perbandingan.png                # Grafik perbandingan hasil
└── README.md
```

---

## Cara Menjalankan

### 1. Clone repositori

```bash
git clone https://github.com/<username>/<nama-repo>.git
cd <nama-repo>
```

### 2. Install dependensi

```bash
pip install -r requirements.txt
```

### 3a. Jalankan aplikasi web

```bash
streamlit run app.py
```

### 3b. Atau buka notebook

```bash
jupyter notebook TA10_Farmakokinetik_StiffODE.ipynb
```

Notebook juga bisa dibuka di **Google Colab** dengan mengunggah file `.ipynb`.

---

## Fitur Aplikasi Web

- Slider interaktif: dosis, volume distribusi $V$, $k_a$, $k_e$, durasi simulasi, dan step size $h$.
- Panel analisis kekakuan: konstanta waktu, rasio kekakuan, dan peringatan otomatis jika $h$ melewati batas stabil Euler.
- Tabel kinerja: waktu komputasi, `nfev`, dan status tiap metode.
- Grafik: kegagalan Euler/RK4, kecocokan Radau/BDF dengan solusi analitik, dan perbandingan `nfev`.

---

## Demo & Tautan

|                       | Tautan                          |
| --------------------- | ------------------------------- |
| Aplikasi web (deploy) | _(tempel link Streamlit Cloud)_ |
| Video penjelasan      | _(tempel link YouTube)_         |
| Laporan               | _(opsional: link laporan PDF)_  |

---

## Referensi

- Fronk, C., & Petzold, L. (2024). _Neural ODEs for Stiff Systems: Implicit Single-Step Methods._
- Thohura, B. S., & Rahman, A. (2013). _Numerical Approach for Solving Stiff Differential Equations: A Comparative Study._ 13(6).
- Morales, L. (2021). _Python and Physics: Runge-Kutta Method._ Medium.
- Dokumentasi SciPy: [`scipy.integrate.solve_ivp`](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.solve_ivp.html)
- Modul Praktikum Pemodelan dan Simulasi, Modul 11: Stiff ODE Solvers.

---

<div align="center">

Dibuat untuk memenuhi Tugas Akhir 10, Praktikum Pemodelan dan Simulasi.

</div>
