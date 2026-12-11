"""MetaSim CO2 - aplicacion web (Flask).
Ejecutar:  python app.py   y abrir http://127.0.0.1:5000
"""
import io, base64
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from flask import Flask, render_template, request
import motor as m

app = Flask(__name__)


def fig_b64(fig):
    buf = io.BytesIO()
    fig.tight_layout()
    fig.savefig(buf, format="png", dpi=110)
    plt.close(fig)
    return base64.b64encode(buf.getvalue()).decode()


def leer_alimentacion(f):
    return [float(f.get("F_" + e, v)) for e, v in zip(m.ESPECIES, m.S11["F"])]


@app.route("/", methods=["GET"])
def inicio():
    return render_template("index.html", tab="k", s11=m.S11, esp=m.ESPECIES, r=None)


@app.route("/constantes", methods=["POST"])
def constantes():
    f = request.form
    t1, t2 = float(f["Tmin"]), float(f["Tmax"])
    T = np.linspace(t1, t2, 50)
    km = [m.k1_mbatha(t + 273.15) for t in T]
    kg = [m.k1_graaf(t + 273.15) for t in T]
    fig, ax = plt.subplots(figsize=(7, 3.8))
    ax.semilogy(T, km, label="Mbatha"); ax.semilogy(T, kg, "--", label="Graaf")
    ax.set_xlabel("T (°C)"); ax.set_ylabel("K₁ (bar⁻²)"); ax.legend(); ax.grid(alpha=.3)
    tabla = [(round(t, 1), m.k1_mbatha(t + 273.15), m.k1_graaf(t + 273.15), m.k2_mbatha(t + 273.15))
             for t in np.linspace(t1, t2, 6)]
    return render_template("index.html", tab="k", s11=m.S11, esp=m.ESPECIES,
                           r={"img": fig_b64(fig), "tabla": tabla})


@app.route("/equilibrio", methods=["POST"])
def equilibrio():
    f = request.form
    F0 = leer_alimentacion(f)
    T, P = float(f["T"]), float(f["P"])
    corr, modelo = f["corr"], f["modelo"] == "pr"
    r = m.solve_case(F0, T, P, corr, modelo)
    Ps = np.linspace(float(f["Pmin"]), float(f["Pmax"]), 13)
    X = [m.solve_case(F0, T, p, corr, modelo)["X_CO2"] for p in Ps]
    fig, ax = plt.subplots(figsize=(7, 3.8))
    ax.plot(Ps, X, "o-"); ax.set_xlabel("P (bar)"); ax.set_ylabel("X CO₂ (%)"); ax.grid(alpha=.3)
    r["img"] = fig_b64(fig)
    r["F0"] = F0
    r["barrido"] = list(zip(Ps.round(1), X))
    return render_template("index.html", tab="eq", s11=m.S11, esp=m.ESPECIES, r=r)


@app.route("/cinetico", methods=["POST"])
def cinetico():
    f = request.form
    F0 = leer_alimentacion(f)
    r = m.reactor_cinetico(F0, float(f["T"]), float(f["P"]), float(f["Tc"]), float(f["ghsv"]))
    fig, ax = plt.subplots(figsize=(7, 3.8))
    ax.plot(r["z"], r["T"], "r", label="T"); ax.set_xlabel("z (m)"); ax.set_ylabel("T (°C)", color="r")
    ax2 = ax.twinx(); ax2.plot(r["z"], r["X_total"], "b"); ax2.set_ylabel("X CO₂ (%)", color="b")
    ax.grid(alpha=.3)
    r["img"] = fig_b64(fig)
    return render_template("index.html", tab="cin", s11=m.S11, esp=m.ESPECIES, r=r)


@app.route("/balance", methods=["POST"])
def balance():
    f = request.form
    Fin = [float(f["in_" + e]) for e in m.ESPECIES]
    Fout = [float(f["out_" + e]) for e in m.ESPECIES]
    r = m.balance_atomos(Fin, Fout)
    r["zip"] = list(zip(["C", "H", "O"], r["entrada"], r["residuo"], r["relativo"]))
    return render_template("index.html", tab="bal", s11=m.S11, esp=m.ESPECIES, r=r)


if __name__ == "__main__":
    import threading, webbrowser
    threading.Timer(2.5, lambda: webbrowser.open("http://127.0.0.1:5000")).start()
    print("MetaSim CO2 en http://127.0.0.1:5000  (no cierre esta ventana)")
    app.run(host="127.0.0.1", port=5000, debug=False)
