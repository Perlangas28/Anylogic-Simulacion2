import numpy as np
import matplotlib.pyplot as plt

# ==============================================================================
# 1. DEFINICIÓN ANALÍTICA DEL MODELO (DOS SISTEMAS M/M/1 EN PARALELO)
# ==============================================================================
def mm1_paralelo_analitico(lam, mu):
    """Calcula las métricas exactas en estado estacionario para 2 colas M/M/1 en paralelo."""
    rho = lam / (2.0 * mu)
    if np.any(rho >= 1.0):
        raise ValueError("El sistema es inestable: se requiere rho = lambda/(2*mu) < 1.")

    P0_linea = 1.0 - rho
    P00_global = (1.0 - rho)**2
    PW = rho
    Lq = (2.0 * rho**2) / (1.0 - rho)   # Total acumulado entre ambas filas (Lq1 + Lq2)
    L  = (2.0 * rho) / (1.0 - rho)      # Total acumulado en el sistema (L1 + L2)
    Wq = rho / (mu * (1.0 - rho))
    W  = 1.0 / (mu * (1.0 - rho))

    return {
        "rho": rho,
        "P0_linea": P0_linea,
        "P00_global": P00_global,
        "PW": PW,
        "Lq": Lq,
        "L": L,
        "Wq": Wq,
        "W": W,
    }

def mm1_distribucion_pn(n, rho):
    """Distribución estacionaria P_n^(i) = P(N_i = n) para cada línea individual."""
    n = np.asarray(n)
    return (1.0 - rho) * (rho**n)

# ==============================================================================
# 2. SIMULACIÓN DE EVENTOS DISCRETOS (CONFIRMACIÓN ESTOCÁSTICA)
# ==============================================================================
def simular_mm1_paralelo(lam, mu, n_clientes=250_000, seed=42):
    """
    Simula dos colas M/M/1 independientes alimentadas por un flujo Poisson(lambda)
    dividido equitativamente con probabilidad 0.5 (sin cambio de fila).
    """
    rng = np.random.default_rng(seed)
    inter_llegadas = rng.exponential(1.0 / lam, size=n_clientes)
    tiempos_servicio = rng.exponential(1.0 / mu, size=n_clientes)
    t_llegada = np.cumsum(inter_llegadas)

    # Asignación aleatoria independiente a la línea 0 o línea 1 (p = 0.5)
    asignacion_linea = rng.integers(0, 2, size=n_clientes)

    servidores_libres = [0.0, 0.0]
    t_inicio_servicio = np.empty(n_clientes)
    t_salida = np.empty(n_clientes)

    for i in range(n_clientes):
        idx = asignacion_linea[i]
        inicio = max(t_llegada[i], servidores_libres[idx])
        fin = inicio + tiempos_servicio[i]
        t_inicio_servicio[i] = inicio
        t_salida[i] = fin
        servidores_libres[idx] = fin

    # Descartamos el 15% inicial como período transitorio (warm-up)
    w_idx = int(0.15 * n_clientes)
    t0, t1 = t_llegada[w_idx], t_llegada[-1]

    esperas_fila = t_inicio_servicio[w_idx:] - t_llegada[w_idx:]
    estancias_totales = t_salida[w_idx:] - t_llegada[w_idx:]

    Wq_sim = np.mean(esperas_fila)
    W_sim  = np.mean(estancias_totales)
    PW_sim = np.mean(esperas_fila > 0.0)

    # Estimación independiente de L = L1 + L2 y Lq = Lq1 + Lq2 por integral temporal
    L_sim = 0.0
    Lq_sim = 0.0
    for idx in (0, 1):
        mask_linea = asignacion_linea == idx
        tl = t_llegada[mask_linea]
        ts = t_salida[mask_linea]

        eventos_t = np.concatenate([tl, ts])
        eventos_delta = np.concatenate([np.ones(len(tl)), -np.ones(len(ts))])
        orden = np.argsort(eventos_t, kind="mergesort")
        eventos_t = eventos_t[orden]
        N_t = np.cumsum(eventos_delta[orden])

        mascara = (eventos_t[:-1] >= t0) & (eventos_t[1:] <= t1)
        dt = np.diff(eventos_t)[mascara]
        N_ventana = N_t[:-1][mascara]
        Nq_ventana = np.maximum(N_ventana - 1, 0)

        L_sim  += np.sum(N_ventana * dt) / np.sum(dt)
        Lq_sim += np.sum(Nq_ventana * dt) / np.sum(dt)

    return {"PW": PW_sim, "Lq": Lq_sim, "L": L_sim, "Wq": Wq_sim, "W": W_sim}

# ==============================================================================
# 3. VERIFICACIÓN NUMÉRICA EN CONSOLA
# ==============================================================================
mu_base = 6.0      # tasa de servicio por servidor (clientes/hora)
lam_ejemplo = 9.0  # tasa de llegada total -> lambda/2 = 4.5 por línea -> rho = 0.75

teorico = mm1_paralelo_analitico(lam_ejemplo, mu_base)
simulado = simular_mm1_paralelo(lam_ejemplo, mu_base)

# Comprobación de normalización y ecuaciones de balance detallado por línea
n_vals = np.arange(0, 60)
pn_vals = mm1_distribucion_pn(n_vals, teorico["rho"])
error_balance = max(
    abs((lam_ejemplo / 2.0) * pn_vals[n] - mu_base * pn_vals[n + 1])
    for n in range(20)
)

print(f"=== VALIDACIÓN CONFIGURACIÓN B: 2x M/M/1 (lambda={lam_ejemplo}, mu={mu_base}, rho={teorico['rho']:.2f}) ===")
print(f"Suma de probabilidades por línea (n=0..59): {np.sum(pn_vals):.10f}")
print(f"Error máx. ecuaciones de balance: {error_balance:.2e}")
print(f"Verificación Ley de Little global (|L - lambda*W|): {abs(teorico['L'] - lam_ejemplo*teorico['W']):.2e}\n")
print(f"{'Métrica':<10} | {'Analítico':>12} | {'Simulación DES':>14} | {'Error Relativo':>14}")
print("-" * 58)
for k in ["PW", "Lq", "L", "Wq", "W"]:
    err = abs(simulado[k] - teorico[k]) / teorico[k] * 100
    print(f"{k:<10} | {teorico[k]:>12.4f} | {simulado[k]:>14.4f} | {err:>13.2f}%")

# ==============================================================================
# 4. SÍNTESIS GRÁFICA (4 PANELES)
# ==============================================================================
plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.3})
fig, axes = plt.subplots(2, 2, figsize=(13, 9), constrained_layout=True)
fig.suptitle(
    "Síntesis Matemática y Validación Estocástica — Configuración B: Dos Sistemas $M/M/1$ en Paralelo",
    fontsize=14, fontweight="bold"
)

# --- PANEL 1: Distribución estacionaria por línea P_n^(i) ---
ax = axes[0, 0]
n_plot = np.arange(0, 13)
estilos = [(0.30, "#1f77b4", "o"), (0.60, "#2ca02c", "s"), (0.85, "#d62728", "^")]

for rho_i, color, marker in estilos:
    p_n = mm1_distribucion_pn(n_plot, rho_i)
    ax.plot(n_plot, p_n, marker=marker, color=color, lw=1.8,
            label=rf"$\rho = {rho_i:.2f}$ ($P_0^{{(i)}} = {p_n[0]:.3f}$)")

ax.axvline(0.5, color="black", ls="--", lw=1.2, alpha=0.7)
ax.text(0.85, 0.45, r"Zona de espera ($N_i \geq 1$)" + "\n" + r"$P_W = \sum_{n=1}^\infty P_n^{(i)} = \rho$",
        fontsize=9, bbox=dict(boxstyle="round,pad=0.3", fc="#f8f9fa", ec="gray"))
ax.set_title("1. Distribución Estacionaria por Línea $P_n^{(i)} = (1-\\rho)\\rho^n$", fontweight="bold")
ax.set_xlabel("Número de clientes en la línea $i$ ($n$)")
ax.set_ylabel("Probabilidad estacionaria $P_n^{(i)}$")
ax.set_xticks(n_plot)
ax.legend()

# Evaluamos curvas continuas y puntos de simulación para distintos valores de rho
rhos_cont = np.linspace(0.02, 0.90, 200)
curvas = mm1_paralelo_analitico(2.0 * mu_base * rhos_cont, mu_base)

rhos_sim = [0.20, 0.40, 0.55, 0.70, 0.80, 0.88]
sims = [simular_mm1_paralelo(2.0 * mu_base * r, mu_base, n_clientes=180_000, seed=200 + i)
        for i, r in enumerate(rhos_sim)]

# --- PANEL 2: Número esperado total de clientes (L, Lq y Servidores Ocupados) ---
ax = axes[0, 1]
ax.plot(rhos_cont, curvas["L"], color="#1f77b4", lw=2.2, label=r"$L = L_1 + L_2 = \frac{2\rho}{1-\rho}$ (Sistema)")
ax.plot(rhos_cont, curvas["Lq"], color="#ff7f0e", lw=2.2, label=r"$L_q = L_{q,1} + L_{q,2} = \frac{2\rho^2}{1-\rho}$ (Fila)")
ax.plot(rhos_cont, 2 * rhos_cont, color="#2ca02c", ls="--", lw=1.8, label=r"$L - L_q = 2\rho$ (Servidores ocupados)")

ax.scatter(rhos_sim, [s["L"] for s in sims], color="#1f77b4", edgecolor="black", zorder=5, label="Simulación ($L, L_q$)")
ax.scatter(rhos_sim, [s["Lq"] for s in sims], color="#ff7f0e", edgecolor="black", zorder=5)

ax.set_title("2. Congestión Total en el Sistema ($L$) y en Fila ($L_q$) vs. $\\rho$", fontweight="bold")
ax.set_xlabel(r"Utilización por servidor $\rho = \lambda / (2\mu)$")
ax.set_ylabel("Número esperado total de clientes")
ax.set_ylim(0, 16)
ax.legend(loc="upper left", fontsize=8.8)

# --- PANEL 3: Tiempos esperados (W, Wq) y Ley de Little ---
ax = axes[1, 0]
ax.plot(rhos_cont, curvas["W"] * 60, color="#9467bd", lw=2.2, label=r"$W = \frac{1}{\mu(1-\rho)}$ (Total)")
ax.plot(rhos_cont, curvas["Wq"] * 60, color="#d62728", lw=2.2, label=r"$W_q = \frac{\rho}{\mu(1-\rho)}$ (En fila)")
ax.axhline(60.0 / mu_base, color="gray", ls=":", lw=1.6, label=rf"Servicio medio $1/\mu = {60/mu_base:.1f}$ min")

ax.scatter(rhos_sim, [s["W"] * 60 for s in sims], color="#9467bd", edgecolor="black", zorder=5, label="Simulación ($W, W_q$)")
ax.scatter(rhos_sim, [s["Wq"] * 60 for s in sims], color="#d62728", edgecolor="black", zorder=5)

ax.set_title(rf"3. Tiempos Esperados ($W, W_q$) para $\mu = {mu_base:.0f}$ clientes/h", fontweight="bold")
ax.set_xlabel(r"Utilización por servidor $\rho = \lambda / (2\mu)$")
ax.set_ylabel("Tiempo promedio (minutos)")
ax.set_ylim(0, 90)
ax.legend(loc="upper left", fontsize=8.8)

# --- PANEL 4: Probabilidad de espera PW y régimen lineal ---
ax = axes[1, 1]
ax.plot(rhos_cont, curvas["PW"], color="#17becf", lw=2.4, label=r"$P_W = \rho$ (Teórico)")
ax.scatter(rhos_sim, [s["PW"] for s in sims], color="#17becf", edgecolor="black", s=55, zorder=5, label="Simulación $\\hat{P}_W$")
ax.fill_between(rhos_cont, 0, curvas["PW"], color="#17becf", alpha=0.12)

ax.set_title("4. Probabilidad de Esperar en Fila ($P_W = 1 - P_0^{(i)}$)", fontweight="bold")
ax.set_xlabel(r"Utilización por servidor $\rho = \lambda / (2\mu)$")
ax.set_ylabel("Probabilidad $P_W$")
ax.set_xlim(0, 1.0)
ax.set_ylim(0, 1.0)
ax.legend(loc="upper left")

plt.savefig("sintesis_2x_mm1.png", dpi=300)
plt.show()