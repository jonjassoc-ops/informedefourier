"""
Simulación de un sistema de modulación AM con portadora (DSB-LC).
Incluye comparación temporal y espectral del caso ideal, ruido, atenuación y distorsión.
Python 3.10+. Ejecutar con: python simulacion_am.py
"""
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import hilbert

BASE = Path(__file__).resolve().parent
FIG = BASE / "figuras"
FIG.mkdir(exist_ok=True)

# Parámetros de muestreo y de la comunicación simulada.
fs = 2000.0                 # Frecuencia de muestreo (Hz)
duracion = 1.0              # Observación (s)
t = np.arange(0, duracion, 1/fs)
fm = 5.0                    # Frecuencia de información (Hz)
fc = 100.0                  # Frecuencia de la portadora (Hz)
Ac = 1.0                    # Amplitud de portadora (V)
mu = 0.70                   # Índice de modulación, 0 < mu < 1
rng = np.random.default_rng(2026)  # Semilla fija para repetir el experimento

# Información normalizada y señal modulada AM convencional:
# s(t) = Ac [1 + mu m(t)] cos(2 pi fc t).
mensaje = np.sin(2*np.pi*fm*t)
portadora = Ac*np.cos(2*np.pi*fc*t)
envolvente = Ac*(1 + mu*mensaje)
am_ideal = envolvente*np.cos(2*np.pi*fc*t)

# Cuatro condiciones del canal/amplificador, comparadas sobre la misma duración.
ruido_snr_db = 10.0
potencia_senal = np.mean(am_ideal**2)
potencia_ruido = potencia_senal / (10**(ruido_snr_db/10))
ruido = rng.normal(0, np.sqrt(potencia_ruido), size=t.size)
am_ruido = am_ideal + ruido

ganancia = 0.40
am_atenuada = ganancia*am_ideal

coef_cubico = 0.25
am_distorsionada = am_ideal + coef_cubico*am_ideal**3

casos = {
    "Ideal": am_ideal,
    "Con ruido (SNR 10 dB)": am_ruido,
    "Atenuación (ganancia 0.40)": am_atenuada,
    "Distorsión cúbica": am_distorsionada,
}

def espectro(x):
    """Espectro unilateral en amplitud, normalizado para señales reales."""
    n = len(x)
    X = np.fft.rfft(x*np.hanning(n))
    f = np.fft.rfftfreq(n, d=1/fs)
    amp = 2*np.abs(X)/np.sum(np.hanning(n))
    amp[0] *= 0.5
    return f, amp

def envolvente_recibida(x):
    """Detector de envolvente ideal mediante la transformada analítica."""
    return np.abs(hilbert(x))

def rmse(a, b):
    return float(np.sqrt(np.mean((a-b)**2)))

# Gráfica 1: mensaje, portadora y señal AM ideal en una ventana corta.
fig, ax = plt.subplots(3, 1, figsize=(10, 8), sharex=False, constrained_layout=True)
ax[0].plot(t, mensaje, color="#147D92")
ax[0].set(title="Señal de información", xlabel="Tiempo (s)", ylabel="Amplitud")
ax[0].set_xlim(0, 0.6); ax[0].grid(alpha=.25)
ax[1].plot(t, portadora, color="#D47732")
ax[1].set(title=f"Portadora de {fc:.0f} Hz", xlabel="Tiempo (s)", ylabel="Amplitud")
ax[1].set_xlim(0, 0.12); ax[1].grid(alpha=.25)
ax[2].plot(t, am_ideal, color="#5B6C9E", lw=1, label="AM")
ax[2].plot(t, envolvente, "--", color="#C44E52", lw=1, label="Envolvente teórica")
ax[2].plot(t, -envolvente, "--", color="#C44E52", lw=1)
ax[2].set(title="AM ideal y su envolvente", xlabel="Tiempo (s)", ylabel="Amplitud")
ax[2].set_xlim(0, 0.6); ax[2].legend(); ax[2].grid(alpha=.25)
fig.savefig(FIG/"01_senales_y_modulacion.png", dpi=180)
plt.close(fig)

# Gráfica 2: señal recibida en tiempo y espectros para cada condición.
fig, ax = plt.subplots(4, 2, figsize=(13, 12), constrained_layout=True)
for row, (nombre, senal) in enumerate(casos.items()):
    ax[row, 0].plot(t, senal, lw=.8, color="#147D92")
    ax[row, 0].set(title=nombre + " — dominio del tiempo", xlabel="Tiempo (s)", ylabel="Amplitud")
    ax[row, 0].set_xlim(0, .12); ax[row, 0].grid(alpha=.25)
    f, amp = espectro(senal)
    ax[row, 1].plot(f, amp, lw=1.1, color="#D47732")
    ax[row, 1].set(title="Espectro de amplitud", xlabel="Frecuencia (Hz)", ylabel="Amplitud")
    ax[row, 1].set_xlim(0, 350); ax[row, 1].grid(alpha=.25)
fig.savefig(FIG/"02_comparacion_canales.png", dpi=180)
plt.close(fig)

# Gráfica 3: salida de un detector de envolvente en cada escenario.
fig, ax = plt.subplots(4, 1, figsize=(11, 10), sharex=True, constrained_layout=True)
for a, (nombre, senal) in zip(ax, casos.items()):
    env = envolvente_recibida(senal)
    a.plot(t, mensaje, color="#222222", lw=1.5, label="Mensaje normalizado")
    # Restar el nivel DC y dividir por mu para comparar el mensaje recuperado.
    recuperado = (env/Ac - 1)/mu
    a.plot(t, recuperado, color="#C44E52", alpha=.8, lw=1, label="Mensaje estimado")
    a.set(title=f"Demodulación por envolvente — {nombre}", ylabel="Amplitud")
    a.set_xlim(0, .6); a.grid(alpha=.25); a.legend(loc="upper right")
ax[-1].set_xlabel("Tiempo (s)")
fig.savefig(FIG/"03_demodulacion_envolvente.png", dpi=180)
plt.close(fig)

# Métricas cuantitativas: error de envolvente frente al caso ideal, relación de RMS
# para atenuación, y SNR medida del ruido inyectado.
env_ideal = envolvente_recibida(am_ideal)
print("SIMULACIÓN AM — parámetros")
print(f"fs={fs:.0f} Hz | duración={duracion:.1f} s | fm={fm:.1f} Hz | fc={fc:.1f} Hz | mu={mu:.2f}")
print(f"Frecuencia de Nyquist={fs/2:.0f} Hz | resolución FFT={fs/len(t):.1f} Hz")
print("\nMÉTRICAS")
print(f"SNR medida del caso con ruido: {10*np.log10(np.mean(am_ideal**2)/np.mean(ruido**2)):.2f} dB")
print(f"Ganancia RMS medida con atenuación: {np.sqrt(np.mean(am_atenuada**2)/np.mean(am_ideal**2)):.3f}")
for nombre, senal in casos.items():
    env = envolvente_recibida(senal)
    print(f"RMSE de envolvente respecto al caso ideal ({nombre}): {rmse(env, env_ideal):.4f}")
print(f"Primeras bandas laterales esperadas: fc-fm={fc-fm:.1f} Hz y fc+fm={fc+fm:.1f} Hz")
print(f"Gráficas guardadas en: {FIG}")

