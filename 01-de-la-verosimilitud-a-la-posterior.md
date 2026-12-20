---
titulo: "De la verosimilitud a la posterior: la estadística clásica y la bayesiana"
curso: "Estadística bayesiana"
posicion: "Capítulo 01 de 13"
url: https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
---

# De la verosimilitud a la posterior: la estadística clásica y la bayesiana

*La fábrica de celdas de litio ya sabía, por experiencia, que alrededor del 3 % de sus celdas sale defectuosa. Después probó seis lotes de 50 y encontró 12 defectuosas en 300. La estadística clásica responde con un intervalo de confianza que no usa la experiencia; la bayesiana junta las dos cosas en una sola distribución para la tasa de falla, Beta(15, 385), con media 0,0375 y una probabilidad de 0,78 de que la tasa pase del 3 %. Este capítulo arma esa maquinaria: qué es una probabilidad, el teorema de Bayes para densidades, la verosimilitud, por qué la regla de parada no importa, el teorema de De Finetti con la urna de Pólya, la predictiva y la actualización lote a lote.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html.

El material de Matemática está en proceso de curado: puede tener errores.

Este curso trata el parámetro de un modelo como algo incierto y describe esa incertidumbre con una distribución de probabilidad. Se apoya en tres cursos anteriores: [Inferencia estadística](https://aaramirez.github.io/mate-inferencia/) (la verosimilitud, la máxima verosimilitud, los intervalos y los contrastes clásicos), [Simulación](https://aaramirez.github.io/mate-simulacion/temario.html) (Monte Carlo y la construcción de los algoritmos de **Monte Carlo por cadenas de Markov**, MCMC por *Markov chain Monte Carlo*) y [Modelos lineales](https://aaramirez.github.io/mate-modelos-lineales/). Lo que ya está allí se nombra y se enlaza; aquí se usa.

**Observación 1.1** (La fábrica). Celdas Ejemplo es la misma fábrica ficticia de celdas de ion de litio del curso de Inferencia estadística, ahora con su red de veinte plantas. Allí, con 7 celdas defectuosas en un lote de 200, el intervalo de Clopper-Pearson del 95 % para la proporción de defectuosas fue (0,0142; 0,0708) ([Inferencia, cap. 6](https://aaramirez.github.io/mate-inferencia/06-intervalos-de-confianza.html)). Aquí la misma pregunta se responde con Bayes. Los datos son ficticios y salen de `celdas.py` con semilla 2026; la práctica de este capítulo lo escribe. El conjunto `lotes` tiene seis lotes de 50 celdas con **2, 1, 3, 1, 2 y 3** defectuosas: los cuatro primeros son las 7 en 200 de Inferencia, y en total son **12 de 300**. La experiencia de la fábrica dice «3 %, con el peso de 100 celdas»: esa es la previa $\text{Beta}(3,97)$, con media 0,03 y el 95 % de su probabilidad entre 0,0063 y 0,0711.

## Dos respuestas a qué es una probabilidad: frecuencia y grado de creencia

> **Imagínalo así.** Un pronóstico dice «70 % de lluvia mañana». Mañana pasa una sola vez: o llueve o no. El 70 % no puede ser la frecuencia de lluvias en infinitas repeticiones de mañana, que no existen. Es una medida de cuánto apuesta el meteorólogo, calibrada con la experiencia: de todos los días en que dijo 70 %, llovió en unos siete de cada diez. Las dos lecturas de la probabilidad conviven en esa frase.

**Definición 1.2** (probabilidad como frecuencia y como creencia). En la lectura **frecuentista** (*frequentist*), la probabilidad de un suceso es el límite de su frecuencia relativa en repeticiones independientes del mismo experimento; los parámetros, como la tasa de falla $p$, son constantes desconocidas y no tienen distribución. En la lectura **bayesiana** o **subjetiva** (*Bayesian, subjective*), la probabilidad es el **grado de creencia** (*degree of belief*) de un observador, sujeto a los axiomas de Kolmogórov; cualquier cantidad desconocida, también un parámetro, puede tener una distribución que describe lo que se sabe de ella.

Las dos lecturas usan los mismos axiomas y las mismas reglas de cálculo ([Probabilidad, cap. 4](https://aaramirez.github.io/mate-probabilidad/04-probabilidad-condicional.html)). Lo que cambia es **a qué se le pone probabilidad**. Para el frecuentista, «la probabilidad de que $p>0{,}03$» no tiene sentido: $p$ es un número fijo y es mayor que 0,03 o no lo es. Lo que sí puede preguntar es qué tan raro sería observar 12 defectuosas en 300 si $p$ fuera 0,03; eso es un valor p, una probabilidad sobre los datos. Para el bayesiano, la pregunta sobre $p$ es la natural, y su respuesta es una probabilidad posterior.

Thomas Bayes la usó así en un ensayo publicado en 1763, después de su muerte; Pierre-Simon Laplace la redescubrió en 1774 y la aplicó, entre otras cosas, a la proporción de nacimientos de varones en París. Bruno de Finetti y Frank Ramsey le dieron en el siglo XX la base subjetiva, y Leonard Savage la unió a la teoría de la decisión en 1954.

*Diagrama: **Dos preguntas distintas sobre la misma fábrica.** A la izquierda, la lectura de frecuencia: $p$ fijo, veinte inspecciones imaginarias de 300 celdas con $p=0{,}03$ y la pregunta qué tan raro sería ver 12. A la derecha, la de creencia: la posterior Beta(15, 385) con el área a la derecha de 0,03 sombreada, $P(p>0{,}03\mid y)=0{,}7775$.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#01-diagrama-1))

## El teorema de Bayes para densidades: la posterior es proporcional a previa por verosimilitud

Bayes para sucesos dice $P(A\mid B)=P(B\mid A)P(A)/P(B)$. La inferencia necesita la versión para un parámetro continuo $\theta$ y datos $y$, que pueden ser discretos (conteos de defectuosas) o continuos (horas de autonomía).

**Definición 1.3** (previa, verosimilitud, evidencia y posterior). Un **modelo bayesiano** da dos densidades (respecto de la medida de Lebesgue o de la de contar). La **previa** (*prior*) $\pi(\theta)$ describe lo que se sabe de $\theta$ antes de ver los datos. El **modelo de los datos** $p(y\mid\theta)$ es la densidad de $y$ para cada $\theta$; vista como función de $\theta$ con $y$ fijo se llama **verosimilitud** (*likelihood*), $L(\theta;y)$. La **evidencia** o **verosimilitud marginal** (*marginal likelihood*) es $m(y)=\int p(y\mid\theta)\pi(\theta)\,d\theta$, y la **posterior** (*posterior*) $\pi(\theta\mid y)$ es la densidad condicional de $\theta$ dado $y$.

**Teorema 1.4** (Bayes para densidades). Si $(\theta,Y)$ tiene densidad conjunta $f(\theta,y)=p(y\mid\theta)\,\pi(\theta)$ y $0<m(y)<\infty$, la densidad condicional de $\theta$ dado $Y=y$ es

$$
\pi(\theta\mid y)=\frac{p(y\mid\theta)\,\pi(\theta)}{m(y)}\ \propto\ \pi(\theta)\,L(\theta;y).\tag{1.1}
$$

**Demostración · [Teorema 1.4](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#bay01-bayes).** La idea: la condicional es la conjunta dividida por la marginal, y la marginal de $Y$ es la integral de la conjunta en $\theta$.

Por el teorema de Tonelli, como $f\ge 0$, la marginal de $Y$ es $m(y)=\int f(\theta,y)\,d\theta$. Para los $y$ con $0<m(y)<\infty$, la función $g(\theta)=f(\theta,y)/m(y)$ es no negativa e integra 1 en $\theta$: es una densidad. Falta ver que es la condicional, es decir, que para conjuntos medibles $A$ y $B$ se cumple $P(\theta\in A,\,Y\in B)=\int_B\bigl(\int_A g\,d\theta\bigr)m(y)\,dy$. El lado derecho es $\int_B\int_A f(\theta,y)\,d\theta\,dy$, porque $g\,m=f$ donde $m>0$, y el conjunto $\{m=0\}$ tiene probabilidad cero para $Y$. Por Tonelli otra vez, eso es $\iint_{A\times B}f$, que es el lado izquierdo. La constante $m(y)$ no depende de $\theta$, de donde sale la proporcionalidad. $\blacksquare$

∎

La consecuencia práctica es enorme: para obtener la posterior basta multiplicar dos funciones de $\theta$ y reconocer el resultado, o dividir por su área. Todo lo demás del curso es elegir la previa, calcular esa área cuando no hay fórmula y usar la posterior para decidir.

**Ejemplo 1.5** (la tasa de falla con la previa de la fábrica). Con 12 defectuosas en 300, $L(p;y)=\binom{300}{12}p^{12}(1-p)^{288}$. La previa es $\pi(p)\propto p^{2}(1-p)^{96}$. Su producto es $p^{14}(1-p)^{384}$, el núcleo de una $\text{Beta}(15,385)$: esa es la posterior, sin integrar nada. Su media es $15/400=0{,}0375$, su moda $14/398=0{,}0352$ y $P(p>0{,}03\mid y)=0{,}7775$. La media queda entre la previa (0,03) y la proporción observada (0,04): $0{,}0375=0{,}25\cdot0{,}03+0{,}75\cdot0{,}04$, con pesos 100/400 y 300/400, las celdas que «aporta» cada fuente. El [cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html) generaliza la cuenta.

*Diagrama: **Previa × verosimilitud ∝ posterior.** Tres paneles con la misma escala: la previa Beta(3, 97), la verosimilitud de 12 en 300 con máximo en 0,04 y la posterior Beta(15, 385), más angosta que las dos y entre ellas.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#01-diagrama-2))

*Diagrama: **El flujo de trabajo bayesiano.** Modelo, previa y comprobación predictiva previa; datos, posterior, diagnóstico del cálculo, comprobación predictiva posterior y decisión. Las flechas punteadas vuelven a la previa o al modelo cuando una comprobación falla.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#01-diagrama-3))

> **Laboratorio interactivo: Bayes paso a paso en una malla: mira multiplicar previa por verosimilitud punto por punto y luego dividir por el área hasta que aparece la posterior**
>
> La malla pone la previa en unos pocos puntos. «2. × verosimilitud» multiplica cada barra por $L(p;y)$; «Punto por punto» lo hace barra por barra. «3. ÷ área» divide por la suma de Δ por las alturas y superpone la posterior exacta. La lectura compara el área con la evidencia exacta $m(y)$ y la media de la malla con la exacta. Baja la malla a 6 puntos: ¿cuánto se equivoca? Cambia la previa a la uniforme y mira mover la posterior.
>
> La malla cubre de 0 al valor donde termina la posterior; cada punto es el centro de un intervalo de ancho Δ. El área es la suma de Δ por la altura de cada barra.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#01-lab-3

### Práctica (en la terminal): Prepara la carpeta del curso y calcula la posterior en una malla

Vas a crear la carpeta de prácticas del curso, `estadistica-bayesiana`, con su entorno virtual y el programa de los datos de la fábrica, y a calcular la posterior de la tasa de falla en una malla de 1501 puntos. Necesitas Python 3.10 o más reciente. Estos comandos crean la carpeta, que usan todas las prácticas, e instalan NumPy, SciPy, pandas, Matplotlib, SymPy, statsmodels, PyMC y ArviZ.

```
# Windows
mkdir $HOME\estadistica-bayesiana
cd $HOME\estadistica-bayesiana
python -m venv .venv
.venv\Scripts\activate
pip install numpy scipy pandas matplotlib sympy statsmodels pymc arviz

# macOS y Linux
mkdir -p ~/estadistica-bayesiana
cd ~/estadistica-bayesiana
python3 -m venv .venv
source .venv/bin/activate
pip install numpy scipy pandas matplotlib sympy statsmodels pymc arviz
```

1. Guarda este programa como `celdas.py` dentro de `estadistica-bayesiana`. Genera los datos de todo el curso; los demás capítulos lo importan con `from celdas import cargar`.

```
"""Los datos de Celdas Ejemplo del curso «Estadística bayesiana».

Celdas Ejemplo es la fábrica ficticia de celdas de ion de litio del curso «Inferencia
estadística»; aquí vuelve con su red de veinte plantas. Datos ficticios, generados con
NumPy y semilla 2026 (cada conjunto empieza su propio generador con esa semilla, así no
depende del orden en que se llamen). Los que vienen de Inferencia (autonomía y fallas
por día) se copian tal cual de ese curso.

Uso:
    python celdas.py              # escribe los CSV en la carpeta actual
    from celdas import cargar     # cargar("lotes") devuelve un DataFrame

Conjuntos (nombre → capítulos donde se usa):
    lotes        6 lotes de 50 celdas y sus defectuosas (caps. 1 a 7)
    fallas       fallas por día en la línea, 60 días, en el orden en que llegaron (caps. 2 y 6)
    autonomia    autonomía de una carga de 20 baterías, horas (caps. 2, 3 y 5)
    plantas      celdas probadas y defectuosas en las 20 plantas (caps. 4 y 11)
    regresion    autonomía contra temperatura y ciclos de 30 baterías (caps. 8 y 9)
    banco        falla o no de 60 celdas en el banco según la temperatura (cap. 10)
    degradacion  capacidad perdida (%) según los ciclos de carga (cap. 10)
    resistencia  resistencia interna medida día a día, 60 días (cap. 12)
    red          tablas de la red de diagnóstico de una celda (cap. 13; ver RED)
"""
from pathlib import Path

import numpy as np
import pandas as pd

SEMILLA = 2026

# Las tablas de probabilidad de la red de diagnóstico (cap. 13).
# Calor: la celda trabajó a alta temperatura. Defecto: defecto de fabricación.
# Degradación (hijos de Calor y Defecto). Autonomía baja e Hinchazón (hijos de Degradación).
RED = {
    "Calor": {"si": 0.20},
    "Defecto": {"si": 0.05},
    "Degradacion": {("no", "no"): 0.02, ("no", "si"): 0.60,
                    ("si", "no"): 0.30, ("si", "si"): 0.90},  # P(Deg = sí | Calor, Defecto)
    "Autonomia_baja": {"no": 0.10, "si": 0.80},  # P(Autonomía baja = sí | Degradación)
    "Hinchazon": {"no": 0.01, "si": 0.40},       # P(Hinchazón = sí | Degradación)
}

def _rng():
    return np.random.default_rng(SEMILLA)

def lotes():
    """Seis lotes de 50 celdas. Los cuatro primeros son las 7 defectuosas en 200 de Inferencia."""
    defectuosas = [2, 1, 3, 1, 2, 3]
    return pd.DataFrame({"lote": range(1, 7), "celdas": 50, "defectuosas": defectuosas})

def fallas():
    """Las 60 fallas por día de Inferencia (suma 127), en un orden de llegada fijo."""
    frec = {0: 8, 1: 17, 2: 14, 3: 11, 4: 4, 5: 4, 6: 1, 7: 1}
    conteos = np.repeat(list(frec), list(frec.values()))
    orden = _rng().permutation(conteos)
    return pd.DataFrame({"dia": range(1, 61), "fallas": orden})

def autonomia():
    """La autonomía de una carga de 20 baterías (horas), la misma de Inferencia."""
    x = [12.10, 11.92, 11.28, 10.06, 13.09, 11.57, 11.82, 11.21, 11.48, 11.06,
         11.93, 12.10, 11.77, 12.54, 10.71, 12.82, 11.10, 11.63, 11.19, 11.52]
    return pd.DataFrame({"bateria": range(1, 21), "horas": x})

def plantas():
    """Veinte plantas: tasa verdadera logit-normal alrededor de 4 %, muestras muy desiguales."""
    rng = _rng()
    n = np.array([3, 8, 12, 20, 25, 30, 40, 50, 60, 75,
                  90, 100, 120, 150, 180, 200, 250, 300, 400, 500])
    rng.shuffle(n)
    logit = np.log(0.04 / 0.96) + rng.normal(0, 0.5, 20)
    p = 1 / (1 + np.exp(-logit))
    y = rng.binomial(n, p)
    return pd.DataFrame({"planta": range(1, 21), "celdas": n, "defectuosas": y,
                         "tasa_verdadera": p.round(4)})

def regresion():
    """30 baterías: autonomía (h) = 13,2 − 0,045·temperatura − 0,18·ciclos (cientos) + N(0; 0,45²)."""
    rng = _rng()
    temp = rng.uniform(10, 45, 30).round(1)
    ciclos = rng.uniform(0, 8, 30).round(1)
    horas = 13.2 - 0.045 * temp - 0.18 * ciclos + rng.normal(0, 0.45, 30)
    return pd.DataFrame({"bateria": range(1, 31), "temperatura": temp, "ciclos": ciclos,
                         "horas": horas.round(2)})

def banco():
    """60 celdas en el banco a 30–70 °C; P(falla) = logística(−10 + 0,18·T)."""
    rng = _rng()
    temp = np.repeat(np.arange(30, 71, 4), [6, 5, 6, 5, 6, 5, 6, 5, 6, 5, 5])
    p = 1 / (1 + np.exp(-(-10 + 0.18 * temp)))
    falla = rng.binomial(1, p)
    return pd.DataFrame({"celda": range(1, 61), "temperatura": temp, "falla": falla})

def degradacion():
    """Capacidad perdida (%) a los 0, 100, …, 1500 ciclos: 25/(1 + e^{−(c−800)/180}) + N(0; 0,8²), sin bajar de 0."""
    rng = _rng()
    c = np.arange(0, 1501, 100)
    y = 25 / (1 + np.exp(-(c - 800) / 180)) + rng.normal(0, 0.8, c.size)
    return pd.DataFrame({"ciclos": c, "perdida": np.clip(y, 0, None).round(2)})

def resistencia():
    """Nivel local: μ_t = μ_{t−1} + N(0; 0,3²), y_t = μ_t + N(0; 1²), μ_0 = 20 mΩ, 60 días."""
    rng = _rng()
    mu = 20 + np.cumsum(rng.normal(0, 0.3, 60))
    y = mu + rng.normal(0, 1.0, 60)
    return pd.DataFrame({"dia": range(1, 61), "medida": y.round(2), "nivel_verdadero": mu.round(3)})

def red():
    """Las tablas de la red como DataFrame largo (variable, padres, P(sí | padres))."""
    filas = [("Calor", "", RED["Calor"]["si"]), ("Defecto", "", RED["Defecto"]["si"])]
    for (c, d), p in RED["Degradacion"].items():
        filas.append(("Degradacion", f"Calor={c}, Defecto={d}", p))
    for g, p in RED["Autonomia_baja"].items():
        filas.append(("Autonomia_baja", f"Degradacion={g}", p))
    for g, p in RED["Hinchazon"].items():
        filas.append(("Hinchazon", f"Degradacion={g}", p))
    return pd.DataFrame(filas, columns=["variable", "padres", "p_si"])

CONJUNTOS = {f.__name__: f for f in [lotes, fallas, autonomia, plantas, regresion, banco,
                                      degradacion, resistencia, red]}

def cargar(nombre):
    """Devuelve el conjunto como DataFrame (lo genera; no hace falta el CSV)."""
    return CONJUNTOS[nombre]()

def guardar(carpeta="."):
    carpeta = Path(carpeta)
    for nombre, f in CONJUNTOS.items():
        f().to_csv(carpeta / f"{nombre}.csv", index=False)
    print(f"{len(CONJUNTOS)} archivos CSV en {carpeta.resolve()}")

if __name__ == "__main__":
    guardar()
```

2. Córrelo una vez para escribir los nueve archivos CSV (*comma-separated values*, valores separados por comas):

```
python celdas.py
```

3. Guarda este programa como `malla_posterior.py` en la misma carpeta.

```
"""Bayes en una malla: previa Beta(3, 97), los seis lotes de la fábrica (12 de 300) y la posterior.

Uso: python malla_posterior.py   (en la carpeta estadistica-bayesiana, junto a celdas.py)
"""
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats
from celdas import cargar

d = cargar("lotes")
print(d)
y, n = int(d["defectuosas"].sum()), int(d["celdas"].sum())
print(f"total: {y} defectuosas en {n} celdas")

p = np.linspace(0, 0.15, 1501)                  # la malla de valores de p
dp = p[1] - p[0]
previa = stats.beta.pdf(p, 3, 97)                # «3 %, con el peso de 100 celdas»
verosim = stats.binom.pmf(y, n, p)               # L(p; y) evaluada en cada punto
producto = previa * verosim
area = np.trapezoid(producto, dx=dp)             # aproxima m(y), la evidencia
posterior = producto / area

media = np.trapezoid(p * posterior, dx=dp)
print(f"área de previa x verosimilitud: {area:.6f}")
print(f"posterior en la malla: media {media:.4f}, máximo en p = {p[np.argmax(posterior)]:.4f}")
exacta = stats.beta(3 + y, 97 + n - y)
print(f"exacta Beta({3 + y}, {97 + n - y}): media {exacta.mean():.4f}, moda {(2 + y) / (98 + n):.4f}")
print(f"mayor diferencia entre la malla y la exacta: {np.max(np.abs(posterior - exacta.pdf(p))):.2e}")
print(f"proporción observada {y / n:.4f}, media previa {3 / 100:.4f}")

plt.plot(p, previa, color="tab:orange", label="previa Beta(3, 97)")
plt.plot(p, verosim / np.trapezoid(verosim, dx=dp), color="tab:blue", ls="--", label="verosimilitud (área 1)")
plt.plot(p, posterior, color="tab:green", lw=2.5, label="posterior")
plt.xlabel("tasa de falla p")
plt.ylabel("densidad")
plt.legend()
plt.title("La posterior queda entre la previa y la verosimilitud")
plt.savefig("malla_posterior.png", dpi=120)
plt.show()
```

4. Ejecútalo:

```
python malla_posterior.py
```

**Qué observar:** el programa imprime los seis lotes y «12 defectuosas en 300 celdas». El área de previa por verosimilitud es $0{,}045967$, la evidencia $m(y)$. La posterior de la malla tiene media $0{,}0375$ y máximo en $0{,}0352$, las mismas cifras de la $\text{Beta}(15,385)$ exacta, y la mayor diferencia entre las dos densidades es del orden de $10^{-12}$. En la gráfica, la posterior queda entre la previa (media 0,03) y la verosimilitud (máximo en 0,04), más cerca de la verosimilitud, que trae 300 celdas contra las 100 de la previa, y es más angosta que las dos. Si usas NumPy anterior a la versión 2.0, cambia `np.trapezoid` por `np.trapz`.

## La verosimilitud como función del parámetro

La verosimilitud ya apareció en Inferencia, donde su máximo da el estimador de máxima verosimilitud ([Inferencia, cap. 3](https://aaramirez.github.io/mate-inferencia/03-metodos-de-estimacion.html)). Aquí importa leerla de otra manera: **los datos quedan fijos y lo que varía es el parámetro**. $L(p;y)$ dice qué tan bien predijo cada valor de $p$ lo que de hecho pasó.

**Observación 1.6** (la verosimilitud no es una densidad del parámetro). Para la binomial, $\int_0^1\binom{n}{y}p^y(1-p)^{n-y}\,dp=\binom ny B(y+1,n-y+1)=\frac{n!}{y!\,(n-y)!}\cdot\frac{y!\,(n-y)!}{(n+1)!}=\frac1{n+1}$. Con $n=300$, el área bajo $L$ es $1/301$, no 1. Y si se reparametriza, por ejemplo con $\phi=\log\frac{p}{1-p}$, la verosimilitud en $\phi$ se obtiene sustituyendo, sin el jacobiano que sí lleva una densidad. Además, $L$ se define salvo una constante que no dependa de $\theta$: multiplicarla por 5 no cambia ninguna conclusión. Por eso se usa la **verosimilitud relativa** $L(\theta;y)/L(\hat\theta;y)$, que vale 1 en el máximo.

Con 12 de 300 el máximo está en $\hat p=0{,}04$. La verosimilitud relativa en $p=0{,}03$ es $0{,}6264$: los datos son un 63 % tan verosímiles con la tasa nominal como con la mejor. Eso no es una probabilidad de que $p=0{,}03$; para hablar de probabilidades sobre $p$ hace falta la previa.

*Diagrama: **La verosimilitud de 12 en 300.** La curva $L(p)/L(0{,}04)$, con máximo en 0,04 y valor 0,6264 en 0,03. Un recuadro recuerda que su área es 1/301: no es una densidad de $p$.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#01-diagrama-4))

## El principio de verosimilitud y por qué la regla de parada no cambia la posterior

Como la posterior solo usa los datos a través de $L(\theta;y)$, y $L$ se define salvo una constante, dos experimentos cuyas verosimilitudes son proporcionales dan la misma posterior. Esa observación tiene nombre.

**Definición 1.7** (principio de verosimilitud). El **principio de verosimilitud** (*likelihood principle*) dice que toda la evidencia que un experimento aporta sobre $\theta$ está en su función de verosimilitud: si dos experimentos con el mismo parámetro dan resultados $y_1$ y $y_2$ con $L_1(\theta;y_1)=c\,L_2(\theta;y_2)$ para todo $\theta$, con $c>0$ que no depende de $\theta$, las conclusiones sobre $\theta$ deben ser las mismas.

**Teorema 1.8** (la posterior cumple el principio de verosimilitud). Si $L_1(\theta;y_1)=c\,L_2(\theta;y_2)$ para todo $\theta$ y las dos evidencias son finitas y positivas, con la misma previa $\pi$ se obtiene la misma posterior: $\pi(\theta\mid y_1)=\pi(\theta\mid y_2)$.

**Demostración · [Teorema 1.8](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#bay01-pv-post).** Por [(1.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#eq:bay01-bayes), $\pi(\theta\mid y_1)=\pi(\theta)L_1(\theta;y_1)/\int\pi L_1$. Sustituyendo $L_1=cL_2$ en el numerador y en el denominador, $c$ sale de la integral y se cancela: queda $\pi(\theta)L_2(\theta;y_2)/\int\pi L_2=\pi(\theta\mid y_2)$. $\blacksquare$

∎

**Ejemplo 1.9** (dos inspectores, los mismos datos). El inspector A decidió probar **60 celdas** y encontró 3 defectuosas: su modelo es binomial, $P(Y=3)=\binom{60}{3}p^3(1-p)^{57}$. El inspector B decidió probar **hasta encontrar la 3.ª defectuosa** y le tomó 60 celdas: su modelo es binomial negativo, $P(N=60)=\binom{59}{2}p^3(1-p)^{57}$, porque la celda 60 es defectuosa y entre las 59 anteriores hay 2. Las verosimilitudes difieren en la constante $\binom{60}3/\binom{59}2=34\,220/1711=20$.

Los dos contrastan $H_0:p=0{,}10$ contra $p<0{,}10$ ([Inferencia, cap. 7](https://aaramirez.github.io/mate-inferencia/07-neyman-pearson.html)). Para A, lo extremo es encontrar pocas defectuosas: el valor p es $P(Y\le3)=0{,}1374$. Para B, lo extremo es tardar mucho en llegar a la tercera: $P(N\ge60)=P(\text{a lo sumo 2 en las primeras 59})=0{,}0573$. Al 10 %, B rechaza y A no. Con previa uniforme, los dos obtienen la misma posterior $\text{Beta}(4,58)$, con media 0,0645 y $P(p<0{,}10\mid y)=0{,}8710$.

La diferencia está en que el valor p suma probabilidades de resultados **que no ocurrieron**, y cuáles son esos depende de lo que el inspector habría hecho. La posterior solo mira el resultado observado. Allan Birnbaum mostró en 1962 que el principio de verosimilitud se sigue de otros dos que casi todo estadístico acepta, el de suficiencia y el de condicionalidad; el argumento sigue discutido, pero la consecuencia para la práctica es clara: en el análisis bayesiano se puede mirar los datos a medida que llegan y parar cuando se quiera, sin corregir la posterior. Eso no vuelve inocua cualquier regla: parar cuando los datos «se ven bien» sí cambia las propiedades frecuentistas de la decisión, y el [cap. 5](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html) compara las dos coberturas.

*Diagrama: **Dos reglas de parada, una posterior.** Dos filas de 60 celdas con las defectuosas en las posiciones 17, 38 y 60. Arriba, A con su valor p binomial 0,1374; abajo, B con su valor p binomial negativo 0,0573. Debajo, la única posterior Beta(4, 58), con $P(p<0{,}10)=0{,}8710$.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#01-diagrama-5))

> **Laboratorio interactivo: Mismos datos, dos reglas de parada: compara el valor p de cada diseño con la posterior, que no cambia**
>
> Mueve el número de celdas probadas, las defectuosas y el valor de la nula. La gráfica dibuja la posterior, la misma para los dos inspectores, con el área a la izquierda de $p_0$; las barras dan el valor p de cada diseño con la línea del 5 %. La lectura muestra las dos constantes de la verosimilitud y su cociente $n/k$. Busca datos en que un inspector rechace al 5 % y el otro no.
>
> Inspector A probó n celdas fijas y encontró k defectuosas (binomial). Inspector B probó hasta encontrar la k-ésima defectuosa y le tomó n celdas (binomial negativa). Los datos son los mismos; la verosimilitud solo cambia en una constante.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#01-lab-2

## Intercambiabilidad y el teorema de representación de De Finetti

¿De dónde sale la idea de que hay un $p$ «verdadero» si la probabilidad es un grado de creencia? De Finetti respondió que no hace falta suponerlo: basta una simetría en lo que se cree sobre las celdas.

**Definición 1.10** (intercambiabilidad). Las variables $y_1,\dots,y_n$ son **intercambiables** (*exchangeable*) si su distribución conjunta no cambia al permutarlas: $P(y_1,\dots,y_n)=P(y_{\sigma(1)},\dots,y_{\sigma(n)})$ para toda permutación $\sigma$. Una sucesión infinita es intercambiable si lo son todos sus tramos finitos.

Las celdas de un lote son intercambiables si lo que se cree de «defectuosa, buena, buena» es lo mismo que de «buena, buena, defectuosa»: solo importa cuántas. Las variables independientes e idénticamente distribuidas son intercambiables, pero no al revés: en el [Proposición 1.12](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#bay01-polya) de abajo, ver una defectuosa sube la probabilidad de que la siguiente también lo sea.

**Teorema 1.11** (De Finetti; versión de Hewitt y Savage). Si $y_1,y_2,\dots$ es una sucesión infinita intercambiable de variables con valores 0 y 1, existe una única medida de probabilidad $Q$ en $[0,1]$ tal que, para todo $n$ y todo $y_1,\dots,y_n$ con $k=\sum y_i$,

$$
P(y_1,\dots,y_n)=\int_0^1p^{k}(1-p)^{n-k}\,dQ(p).\tag{1.2}
$$

Además, la proporción $\frac1n\sum_{i\le n}y_i$ converge casi seguramente a una variable con distribución $Q$.

No se demuestra aquí: Bruno de Finetti lo probó para variables binarias en 1931 y Edwin Hewitt y Leonard Savage lo extendieron a espacios generales en 1955. La idea de la demostración: los primeros $n$ valores de un tramo de $N$ intercambiables se comportan como extracciones sin reposición de una urna que contiene los $N$ valores del tramo; al hacer $N\to\infty$, sacar sin reposición se parece cada vez más a sacar con reposición, y la composición de la urna se vuelve la $p$ de la mezcla. El teorema dice que **creer en la intercambiabilidad es lo mismo que creer en un modelo binomial con una previa** $Q$: la tasa $p$ aparece como el límite de la proporción observada, y la previa, como la creencia sobre ese límite.

**Proposición 1.12** (la urna de Pólya es una mezcla beta-Bernoulli). Una urna tiene $a>0$ bolas defectuosas y $b>0$ buenas. En cada paso se saca una al azar, se anota su color $y_i$ (1 si es defectuosa), se devuelve y se agrega otra del mismo color. Para cualquier sucesión $y_1,\dots,y_n$ con $k$ unos,

$$
P(y_1,\dots,y_n)=\frac{B(a+k,\;b+n-k)}{B(a,b)}=\int_0^1p^k(1-p)^{n-k}\,\frac{p^{a-1}(1-p)^{b-1}}{B(a,b)}\,dp.\tag{1.3}
$$

Las sacadas son intercambiables, la medida de De Finetti es $\text{Beta}(a,b)$ y la proporción de defectuosas en la urna converge a una variable $\text{Beta}(a,b)$.

**Demostración · [Proposición 1.12](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#bay01-polya).** La idea: el numerador de cada paso solo depende de cuántas bolas de ese color ya salieron, no de cuándo.

Antes del paso $j$ hay $a+b+j-1$ bolas, así que los denominadores dan $(a+b)(a+b+1)\cdots(a+b+n-1)$. Cuando sale la $i$-ésima defectuosa, sin importar en qué paso, hay $a+i-1$ defectuosas, y cuando sale la $i$-ésima buena hay $b+i-1$ buenas. El producto de los numeradores es $a(a+1)\cdots(a+k-1)\cdot b(b+1)\cdots(b+n-k-1)$, que solo depende de $k$: las sacadas son intercambiables. Con $a(a+1)\cdots(a+k-1)=\Gamma(a+k)/\Gamma(a)$,

$$
P(y_1,\dots,y_n)=\frac{\Gamma(a+k)\,\Gamma(b+n-k)}{\Gamma(a)\,\Gamma(b)}\cdot\frac{\Gamma(a+b)}{\Gamma(a+b+n)}=\frac{B(a+k,b+n-k)}{B(a,b)}.
$$

La integral de la derecha de [(1.3)](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#eq:bay01-polya) es $B(a+k,b+n-k)/B(a,b)$ por la definición de la función beta, así que la igualdad vale. La sucesión infinita de sacadas es intercambiable, y por la unicidad en el [Teorema 1.11](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#bay01-finetti) su medida $Q$ es $\text{Beta}(a,b)$. La proporción en la urna después de $n$ sacadas es $(a+k)/(a+b+n)$, que tiene el mismo límite que $k/n$; por el teorema, ese límite tiene distribución $\text{Beta}(a,b)$. $\blacksquare$

∎

La intercambiabilidad finita no alcanza. Una urna con una bola defectuosa y una buena, de la que se sacan las dos **sin** reposición, da $P(1,0)=P(0,1)=\tfrac12$ y $P(1,1)=P(0,0)=0$: es intercambiable. Si fuera una mezcla como [(1.2)](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#eq:bay01-finetti), $\int p^2\,dQ=0$ obligaría a $Q$ a estar en $p=0$ y $\int(1-p)^2\,dQ=0$ a estar en $p=1$, lo que es imposible. Esa sucesión no se puede extender a una infinita intercambiable.

*Diagrama: **La urna de Pólya.** Una urna con 2 defectuosas y 3 buenas; tres sacadas con la bola agregada marcada y la proporción de cada paso: 0,400, 0,500, 0,429 y 0,500. Abajo, la regla: tras $k$ defectuosas en $n$ sacadas, la próxima es defectuosa con probabilidad $(2+k)/(5+n)$.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#01-diagrama-6))

*Diagrama: **De Finetti como experimento en dos etapas.** Primero se sortea $p$ de la previa, una sola vez; después las celdas salen independientes con probabilidad $p$. Quien no conoce $p$ ve una sucesión intercambiable que no es independiente.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#01-diagrama-7))

> **Laboratorio interactivo: La urna de Pólya: saca bolas con una semilla, mira la proporción estabilizarse en un valor distinto en cada corrida y el histograma de esos límites dibujar la previa beta de De Finetti**
>
> Elige cuántas bolas defectuosas y buenas tiene la urna al inicio y cuántas sacadas hace cada corrida. «Una corrida» dibuja el camino de la proporción; «Mil corridas» junta las proporciones finales en un histograma, por tandas, con la densidad $\text{Beta}(a,b)$ encima. La lectura compara la media y la desviación de los límites con las de la beta. Prueba $a=b=1$: los límites se reparten parejo entre 0 y 1.
>
> En cada sacada se mira el color de una bola al azar, se devuelve y se agrega otra del mismo color. La urna «aprende» de sus propias sacadas.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#01-lab-4

## La distribución predictiva: previa predictiva y posterior predictiva

La fábrica no solo quiere saber $p$: quiere saber cuántas celdas defectuosas traerá el próximo lote. Eso es una predicción de un dato, no de un parámetro.

**Definición 1.13** (previa predictiva y posterior predictiva). La **previa predictiva** (*prior predictive*) de un dato $\tilde y$ es $m(\tilde y)=\int p(\tilde y\mid\theta)\pi(\theta)\,d\theta$: lo que el modelo espera ver antes de los datos. La **posterior predictiva** (*posterior predictive*) es la distribución de $\tilde y$ dados los datos observados, $p(\tilde y\mid y)$.

**Proposición 1.14** (la predictiva promedia el modelo con la posterior). Si $\tilde y$ y $y$ son condicionalmente independientes dado $\theta$,

$$
p(\tilde y\mid y)=\int p(\tilde y\mid\theta)\,\pi(\theta\mid y)\,d\theta.\tag{1.4}
$$

**Demostración · [Proposición 1.14](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#bay01-pred-post).** La densidad conjunta de $(\tilde y,\theta)$ dado $y$ es $p(\tilde y,\theta\mid y)=p(\tilde y\mid\theta,y)\,\pi(\theta\mid y)$, por la definición de densidad condicional aplicada dentro de la ley condicionada a $y$. La independencia condicional da $p(\tilde y\mid\theta,y)=p(\tilde y\mid\theta)$. Integrando en $\theta$ se obtiene la marginal de $\tilde y$ dado $y$, que es [(1.4)](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#eq:bay01-predictiva). $\blacksquare$

∎

Para la binomial con posterior $\text{Beta}(a,b)$, la predictiva de $\tilde y$ defectuosas en $m$ celdas es la **beta-binomial** (*beta-binomial*): $P(\tilde y=k\mid y)=\binom mk B(a+k,b+m-k)/B(a,b)$, la misma cuenta de [(1.3)](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#eq:bay01-polya) multiplicada por las $\binom mk$ maneras de ordenar.

**Ejemplo 1.15** (el lote 7). Con la posterior $\text{Beta}(15,385)$, la predictiva para un lote de 50 da $P(0)=0{,}165$, $P(1)=0{,}285$, $P(2)=0{,}258$, $P(3)=0{,}163$, $P(4)=0{,}080$, $P(5)=0{,}032$, $P(6)=0{,}011$ y $P(7)=0{,}003$, con media $50\cdot15/400=1{,}875$. Si se fijara $p$ en su media, la binomial con $p=0{,}0375$ daría $P(0)=0{,}148$ y varianza $1{,}805$; la predictiva tiene varianza $2{,}025$, porque suma la incertidumbre sobre $p$. Antes de cualquier lote, la previa predictiva con $\text{Beta}(3,97)$ era más ancha: $P(0)=0{,}290$, $P(1)=0{,}298$, $P(2)=0{,}202$, $P(3)=0{,}112$, $P(4)=0{,}055$ y $P(5)=0{,}025$.

La previa predictiva sirve para revisar la previa: si con ella el modelo espera lotes con 20 defectuosas de 50, la previa dice algo que nadie cree. El [cap. 3](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html) la usa así, y la posterior predictiva, para comparar el modelo con los datos, es del [cap. 6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html).

*Diagrama: **Previa predictiva y posterior predictiva de un lote de 50.** Barras claras con Beta(3, 97) y oscuras con Beta(15, 385), con sus probabilidades. Los puntos, la binomial con $p$ fija en 0,0375, más angosta.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#01-diagrama-8))

> **Laboratorio interactivo: Juego de predicción: antes de abrir el siguiente lote, apuesta con la posterior predictiva cuántas piezas fallarán y compara tu apuesta con el resultado**
>
> Apuesta cuántas defectuosas traerá el próximo lote de 50 (con el deslizador o tocando la gráfica) y pulsa «Abrir el lote». Se muestran la predictiva, el resultado y la probabilidad que la predictiva le daba a tu apuesta. «Siguiente lote» actualiza la posterior con lo que salió. Los lotes 1 a 6 son los de la fábrica; desde el 7, se simulan con la semilla. El marcador compara tus aciertos con los de apostar siempre la moda.
>
> También puedes apostar con un clic o un toque sobre la gráfica. Los lotes 1 a 6 son los de la fábrica; desde el 7 se simulan con la semilla de la lectura: primero se sortea p de la posterior actual y después las 50 celdas.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#01-lab-5

## Actualización secuencial: la posterior de hoy es la previa de mañana

La fábrica no recibe los 300 resultados de una vez: los recibe lote a lote. ¿Da lo mismo actualizar seis veces que una?

**Teorema 1.16** (actualización secuencial). Si $y_1$ y $y_2$ son condicionalmente independientes dado $\theta$,

$$
\pi(\theta\mid y_1,y_2)=\frac{p(y_2\mid\theta)\,\pi(\theta\mid y_1)}{p(y_2\mid y_1)}.\tag{1.5}
$$

Es decir: la posterior tras $y_1$ hace de previa para $y_2$, y el resultado es la posterior con los dos datos juntos. En particular, el orden en que llegan no importa.

**Demostración · [Teorema 1.16](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#bay01-secuencial).** Por [(1.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#eq:bay01-bayes) con los dos datos y la independencia condicional, $\pi(\theta\mid y_1,y_2)=p(y_1\mid\theta)\,p(y_2\mid\theta)\,\pi(\theta)/m(y_1,y_2)$. Por [(1.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#eq:bay01-bayes) con $y_1$, $p(y_1\mid\theta)\pi(\theta)=m(y_1)\,\pi(\theta\mid y_1)$. Sustituyendo, $\pi(\theta\mid y_1,y_2)=p(y_2\mid\theta)\,\pi(\theta\mid y_1)\cdot m(y_1)/m(y_1,y_2)$. Como $m(y_1,y_2)=m(y_1)\,p(y_2\mid y_1)$ por la definición de densidad condicional, la constante es $1/p(y_2\mid y_1)$. Por la [Proposición 1.14](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#bay01-pred-post), $p(y_2\mid y_1)=\int p(y_2\mid\theta)\pi(\theta\mid y_1)\,d\theta$, que es justo el área del numerador. El caso de $n$ datos sale por inducción, y la expresión con todos juntos es simétrica en el orden. $\blacksquare$

∎

**Ejemplo 1.17** (los seis lotes, uno por uno). Con la previa $\text{Beta}(3,97)$ y cada lote sumando sus defectuosas al primer parámetro y sus buenas al segundo: lote 1 (2 de 50), $\text{Beta}(5,145)$, media 0,0333; lote 2 (1), $\text{Beta}(6,194)$, 0,0300; lote 3 (3), $\text{Beta}(9,241)$, 0,0360; lote 4 (1), $\text{Beta}(10,290)$, 0,0333; lote 5 (2), $\text{Beta}(12,338)$, 0,0343; lote 6 (3), $\text{Beta}(15,385)$, 0,0375. Tras el lote 4, que completa las 7 en 200 de Inferencia, el intervalo central del 95 % es (0,0162; 0,0564), comparable con el de Clopper-Pearson (0,0142; 0,0708) pero más angosto, porque suma las 100 celdas de la experiencia. El ancho del intervalo baja de 0,0648 con la previa a 0,0370 tras el lote 6.

Este es el modo en que trabaja un sistema que aprende en línea: no guarda los datos viejos, guarda la posterior. Con previas conjugadas, como aquí, esa posterior son dos números. La evidencia de todos los datos resulta ser el producto de las predictivas de cada lote dado los anteriores, $m(y_1,\dots,y_n)=\prod_ip(y_i\mid y_{1:i-1})$, y el [cap. 6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html) usa esa identidad para comparar modelos.

*Diagrama: **La cadena de lotes.** De Beta(3, 97) a Beta(15, 385) en seis pasos, cada uno con las defectuosas del lote y la media resultante; abajo, la misma posterior de una sola vez.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#01-diagrama-9))

*Diagrama: **La posterior se angosta.** La previa y las seis posteriores superpuestas, y el ancho del intervalo del 95 % lote a lote: 6,5; 5,6; 4,7; 4,6; 4,0; 3,8 y 3,7 puntos porcentuales.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#01-diagrama-10))

> **Laboratorio interactivo: Lote a lote: agrega piezas buenas y defectuosas y mira cómo la posterior de la tasa de falla se angosta y se mueve**
>
> Agrega celdas una por una o lotes completos. «Siguiente lote de la fábrica» carga los seis lotes reales en orden y llega a Beta(15, 385); «Lote simulado de 50» sortea un lote con la $p$ verdadera del deslizador y la semilla de la lectura, y marca esa $p$ con una línea discontinua. Las posteriores anteriores quedan en trazo tenue. Cambia la previa a la uniforme o a la de Jeffreys y mira cuánto pesa con pocos datos y cuánto con 300.
>
> Cada celda buena suma 1 a b y cada defectuosa suma 1 a a. «Siguiente lote de la fábrica» agrega los lotes reales en su orden (2, 1, 3, 1, 2 y 3 defectuosas de 50). Los lotes simulados usan la semilla de la lectura.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#01-lab-1

> **En la práctica.** **Dónde vive Bayes hoy.** Las plataformas de pruebas A/B de productos digitales informan «la probabilidad de que la variante B sea mejor», una probabilidad posterior con previas beta sobre las tasas de conversión, y permiten mirar los resultados cada día sin la corrección que exigiría un valor p. Los filtros de correo no deseado bayesianos, popularizados por el ensayo «A Plan for Spam» de Paul Graham en 2002, combinan la evidencia de cada palabra con una probabilidad previa. En confiabilidad y mantenimiento predictivo, las tasas de falla de un componente se estiman con una previa armada con el historial del fabricante y se actualizan con cada lote, como en este capítulo. Para modelos sin fórmula, PyMC y Stan calculan la posterior con muestras ([cap. 7](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html)); `scipy.stats.beta` y `scipy.stats.betabinom` bastan para los casos conjugados.

## Ejercicios

**Ejercicio 1.1** ★☆☆. Con la previa uniforme $\text{Beta}(1,1)$, ¿cuál es la posterior de $p$ después de los lotes 1 a 3 (6 defectuosas en 150)? Da su media.

**Pista.** Multiplica $p^0(1-p)^0$ por $p^6(1-p)^{144}$ y reconoce el núcleo.

**Solución.** $\text{Beta}(7,145)$, con media $7/152=0{,}0461$. Con la previa de la fábrica sería $\text{Beta}(9,241)$, media 0,0360: la experiencia tira hacia el 3 %.

**Ejercicio 1.2** ★☆☆. Con la previa $\text{Beta}(3,97)$, calcula la probabilidad previa predictiva de que un lote de 50 no tenga ninguna defectuosa.

**Pista.** $P(0)=B(3,97+50)/B(3,97)$; escribe las funciones beta con factoriales o con la función gamma.

**Solución.** $B(3,147)/B(3,97)=\frac{\Gamma(147)\,\Gamma(100)}{\Gamma(150)\,\Gamma(97)}=\frac{99\cdot98\cdot97}{149\cdot148\cdot147}=\frac{941\,094}{3\,241\,644}=0{,}290$.

**Ejercicio 1.3** ★★☆. En la urna de Pólya con $a=2$ y $b=3$, calcula la probabilidad de que las dos primeras sacadas sean defectuosas de dos maneras: paso a paso y con [(1.3)](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#eq:bay01-polya). ¿Es mayor o menor que $(2/5)^2$? ¿Qué dice eso de la independencia?

**Pista.** Paso a paso: $\frac25\cdot\frac36$. Con la fórmula, $B(4,3)/B(2,3)$.

**Solución.** $\frac25\cdot\frac36=\frac15$. Con la fórmula, $B(4,3)=\frac{3!\,2!}{6!}=\frac1{60}$ y $B(2,3)=\frac{1!\,2!}{4!}=\frac1{12}$, cociente $\frac{12}{60}=\frac15$. Es mayor que $\frac4{25}$: ver una defectuosa sube la probabilidad de la siguiente, $P(y_2=1\mid y_1=1)=\frac12>\frac25$. Las sacadas son intercambiables pero no independientes.

**Ejercicio 1.4** ★★☆. Demuestra que si $y_1,\dots,y_n$ es una mezcla como [(1.2)](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#eq:bay01-finetti), entonces $\text{Cov}(y_1,y_2)=\text{Var}_Q(p)\ge0$. ¿Cuánto vale para la urna de Pólya con $a=2$, $b=3$?

**Pista.** $E(y_1y_2)=\int p^2\,dQ$ y $E(y_1)=\int p\,dQ$.

**Solución.** $\text{Cov}(y_1,y_2)=\int p^2\,dQ-(\int p\,dQ)^2=\text{Var}_Q(p)$. Con $Q=\text{Beta}(2,3)$, $\text{Var}=\frac{2\cdot3}{5^2\cdot6}=0{,}04$; comprobación: $P(1,1)-(2/5)^2=0{,}2-0{,}16=0{,}04$.

**Ejercicio 1.5** ★★☆. Antes de abrir el lote 6, la posterior era $\text{Beta}(12,338)$. Calcula la probabilidad predictiva de que el lote 6 traiga exactamente 3 defectuosas.

**Pista.** Beta-binomial con $m=50$, $k=3$: $\binom{50}3B(15,385)/B(12,338)$. Usa `scipy.stats.betabinom(50, 12, 338).pmf(3)`.

**Solución.** $0{,}146$. La moda de esa predictiva es 1, con $P(1)=0{,}304$: el lote 6 trajo algo más de lo más probable, y por eso la media posterior subió de 0,0343 a 0,0375.

**Ejercicio 1.6** ★★★. Un tercer inspector usa una regla de parada cualquiera que solo depende de lo ya observado: por ejemplo, parar si la proporción pasa de 5 % después de 30 celdas o al llegar a 200. Demuestra que, si termina con $k$ defectuosas en $n$ celdas, su verosimilitud es proporcional a $p^k(1-p)^{n-k}$, y que su posterior es la misma de los otros dos.

**Pista.** La probabilidad de la sucesión observada $y_1,\dots,y_n$ es el producto de las probabilidades de cada celda por la indicadora de que la regla no paró antes de $n$ y paró en $n$. Esa indicadora es función de los datos, no de $p$.

**Solución.** $P(y_1,\dots,y_n,\ N=n)=\prod_ip^{y_i}(1-p)^{1-y_i}\cdot\mathbf 1\{\text{la regla para en }n\text{ con }y_1,\dots,y_n\}=p^k(1-p)^{n-k}\cdot c(y)$, con $c(y)\in\{0,1\}$ que no depende de $p$ y vale 1 para la sucesión que se observó. Por el [Teorema 1.8](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#bay01-pv-post), con la misma previa la posterior es $\pi(p)\,p^k(1-p)^{n-k}$ normalizada.

**Ejercicio 1.7** ★★★. Demuestra con la varianza total que la predictiva de $\tilde y$ defectuosas en $m$ celdas cumple $\text{Var}(\tilde y\mid y)=m\,E[p(1-p)\mid y]+m^2\,\text{Var}(p\mid y)$, y calcula los dos sumandos para el lote 7 con $\text{Beta}(15,385)$.

**Pista.** Condiciona en $p$: $E(\tilde y\mid p)=mp$ y $\text{Var}(\tilde y\mid p)=mp(1-p)$. Para la beta, $\text{Var}(p)=\frac{ab}{(a+b)^2(a+b+1)}$.

**Solución.** $\text{Var}(\tilde y\mid y)=E[\text{Var}(\tilde y\mid p)]+\text{Var}[E(\tilde y\mid p)]=m\,E[p(1-p)]+m^2\text{Var}(p)$. Con $\text{Var}(p)=\frac{15\cdot385}{400^2\cdot401}=9{,}0\cdot10^{-5}$ y $E[p(1-p)]=0{,}0375-(9{,}0\cdot10^{-5}+0{,}0375^2)=0{,}0360$: el primer sumando es $1{,}800$ y el segundo $0{,}225$, total $2{,}025$. La binomial con $p$ fija solo tiene algo parecido al primero ($1{,}805$).

## Con la IA

### Prompt para la IA: ¿Frecuentista o bayesiano?

```
Te voy a describir una pregunta de mi trabajo que quiero responder con datos (por ejemplo, si una tasa de falla subió o si un cambio mejoró una métrica). Ayúdame a escribirla de las dos maneras: como contraste con valor p y como probabilidad posterior. Dime qué previa razonable usaría, qué datos necesito y qué diría cada respuesta con palabras que entienda mi jefe.
```

### Prompt para la IA: Revisa mi demostración de la urna de Pólya

```
Te voy a pasar mi demostración de que la urna de Pólya con a defectuosas y b buenas da sucesiones intercambiables con probabilidad B(a + k, b + n − k)/B(a, b). Revisa el argumento de los numeradores, el paso a la función gamma y la conclusión sobre la medida de De Finetti. Señala el primer error sin darme la demostración completa.
```

## La idea clave

Una probabilidad puede describir lo que se sabe, y entonces también el parámetro tiene distribución. El teorema de Bayes para densidades dice cómo cambia: la posterior es la previa por la verosimilitud, dividida por la evidencia. Como solo entra la verosimilitud, y ella se define salvo una constante, la regla de parada no cambia la posterior, aunque sí el valor p. De Finetti muestra que creer en la intercambiabilidad equivale a creer en un modelo con una previa, y la urna de Pólya lo hace visible. La predictiva promedia el modelo con la posterior para anticipar el próximo lote, y la actualización secuencial convierte la posterior de hoy en la previa de mañana: la fábrica pasó de Beta(3, 97) a Beta(15, 385) en seis lotes. **Posterior ∝ previa × verosimilitud: toda la inferencia bayesiana es esa proporcionalidad y su constante de normalización.**

## Pruébate

### Pruébate

- **¿Por qué para un frecuentista no tiene sentido «la probabilidad de que $p>0{,}03$»?**
  Respuesta: Porque $p$ es una constante desconocida, no un resultado repetible; solo los datos tienen distribución.
- **¿Qué cambia en la posterior si se multiplica la verosimilitud por 7?**
  Respuesta: Nada: la constante sale de la integral de la evidencia y se cancela.
- **¿Por qué el valor p depende de la regla de parada y la posterior no?**
  Respuesta: El valor p suma probabilidades de resultados no observados, que dependen del diseño; la posterior solo usa la verosimilitud del resultado observado.
- **¿Las variables intercambiables son independientes?**
  Respuesta: No necesariamente: en la urna de Pólya, ver una defectuosa sube la probabilidad de la siguiente.
- **¿Por qué la predictiva del lote 7 es más ancha que la binomial con $p$ fija?**
  Respuesta: Porque además de la variación binomial incluye la incertidumbre sobre $p$.
- **¿Importa el orden en que llegan los lotes?**
  Respuesta: No: la posterior final es la misma, Beta(15, 385), en cualquier orden.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es un «libro holandés» (*Dutch book*) y por qué obliga a que los grados de creencia cumplan los axiomas de la probabilidad?
   Pista: busca «Dutch book argument de Finetti coherence».
2. ¿Cuál es el argumento de Birnbaum de 1962 y por qué Deborah Mayo lo discutió en 2014?
   Pista: busca «Birnbaum likelihood principle Mayo 2014 Statistical Science».
3. ¿Qué es el problema de mirar los datos muchas veces (*optional stopping*) en las pruebas A/B y cómo lo tratan las plataformas que usan valores p?
   Pista: busca «peeking problem A/B testing sequential testing».
4. ¿Qué es una martingala y cómo prueba que la proporción de la urna de Pólya converge?
   Pista: busca «Pólya urn martingale convergence».
5. ¿Qué dice el teorema de Cox sobre las reglas que debe cumplir un razonamiento plausible?
   Pista: busca «Cox's theorem plausible reasoning Jaynes».

## Para saber más

### Para saber más

- [Bayes' theorem](https://en.wikipedia.org/wiki/Bayes%27_theorem) · el teorema, su historia y sus formas, en inglés
- [Likelihood principle](https://en.wikipedia.org/wiki/Likelihood_principle) · el principio de verosimilitud y el ejemplo de la regla de parada, en inglés
- [De Finetti's theorem](https://en.wikipedia.org/wiki/De_Finetti%27s_theorem) · el teorema de representación y sus extensiones, en inglés
- [Pólya urn model](https://en.wikipedia.org/wiki/P%C3%B3lya_urn_model) · la urna y su relación con la beta-binomial, en inglés
- [Posterior predictive distribution](https://en.wikipedia.org/wiki/Posterior_predictive_distribution) · la previa y la posterior predictivas, en inglés
- [Bayesian Data Analysis](https://sites.stat.columbia.edu/gelman/book/) · el libro de Gelman y otros, con su versión en PDF gratuita, en inglés
- [scipy.stats.betabinom](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.betabinom.html) · la beta-binomial en SciPy, en inglés
