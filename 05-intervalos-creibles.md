---
titulo: "Intervalos creíbles y la asintótica de la posterior"
curso: "Estadística bayesiana"
posicion: "Capítulo 05 de 13"
url: https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
---

# Intervalos creíbles y la asintótica de la posterior

*Después de seis lotes, la fábrica tiene la posterior Beta(15, 385) para su tasa de celdas defectuosas, y la jefatura pregunta lo de siempre: ¿entre qué valores está? La respuesta bayesiana se lee como todo el mundo quisiera leer un intervalo de confianza: con probabilidad 0,95, la tasa está entre 0,0212 y 0,0582, dado lo observado. Este capítulo construye esos intervalos (el de colas iguales y el de máxima densidad, que es el más corto), los compara con los de Inferencia estadística, aproxima la posterior por una normal con el método de Laplace, enuncia el teorema de Bernstein-von Mises, que explica por qué con muchos datos los dos mundos coinciden, y pasa a varias dimensiones, donde la región creíble es una elipse y no un rectángulo.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html.

El material de Matemática está en proceso de curado: puede tener errores.

El [cap. 4](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html) resumió la posterior en un número: la media, la mediana, la moda o el cuantil que pedía la pérdida. Un número solo no dice cuánto se sabe. Este capítulo resume la posterior en un **conjunto** de valores y le pone una probabilidad. Usa la posterior Beta(15, 385) de los seis lotes del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html), la gamma de las fallas del [cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html) y, al final, los coeficientes de una regresión.

## El intervalo creíble: probabilidad posterior del parámetro

> **Imagínalo así.** Un pescador mira el sonar y dice: «el cardumen está entre la boya roja y la verde, estoy 95 % seguro». Habla del cardumen de hoy, con lo que vio hoy. Otro pescador, más prudente, dice: «mi método de poner boyas acierta 95 de cada 100 días». Habla de su método, no del cardumen. El primero da un **intervalo creíble**; el segundo, uno de confianza. Los dos pueden poner las boyas en el mismo lugar, pero no afirman lo mismo.

**Observación 5.1** (La fábrica). Celdas Ejemplo, la fábrica ficticia de celdas de ion de litio de Inferencia estadística, probó seis lotes de 50 celdas y encontró 2, 1, 3, 1, 2 y 3 defectuosas: 12 de 300. Con su previa $\text{Beta}(3,97)$, «la experiencia dice 3 %, con el peso de 100 celdas», la posterior de la proporción de defectuosas $p$ es $\text{Beta}(15,385)$, de media 0,0375 ([cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html)). Las 60 fallas diarias de la línea dan la posterior $\text{Gamma}(132,62)$ para la tasa $\lambda$ de fallas por día, con forma y tasa ([cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html)). Los datos son ficticios y salen de `celdas.py` con semilla 2026.

**Definición 5.2** (conjunto creíble). Sea $\pi(\theta\mid y)$ la posterior de $\theta\in\Theta$. Un **conjunto creíble** (*credible set*) de nivel $1-\alpha$ es un conjunto $C(y)\subseteq\Theta$ con

$$
\Pi\bigl(\theta\in C(y)\mid y\bigr)=\int_{C(y)}\pi(\theta\mid y)\,d\theta\ \ge\ 1-\alpha .\tag{5.1}
$$

Si $\Theta\subseteq\mathbb R$ y $C(y)$ es un intervalo, se llama **intervalo creíble** (*credible interval*). En R se dice también intervalo de probabilidad posterior.

La probabilidad de [(5.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#eq:bay05-creible) es sobre $\theta$, con los datos fijos: es la que se calcula con la posterior. Con una posterior continua se pide la igualdad; con una discreta, el «$\ge$» permite llegar al nivel aunque no se pueda exactamente.

Un ejemplo y un contraejemplo. Para la fábrica, $(0{,}0212;\ 0{,}0582)$ es un intervalo creíble del 95 %: la posterior pone 2,5 % de su masa a cada lado. El intervalo $(0{,}0212;\ 1)$ también tiene al menos 95 %, pero no sirve para nada: la definición se cumple con conjuntos enormes, y hace falta un criterio para elegir, que es la sección siguiente. Y el intervalo de Wald de Inferencia, $(0{,}0178;\ 0{,}0622)$ con los mismos 12 en 300, **no** es un intervalo creíble de nada mientras no se diga con qué previa: su 95 % es otra cosa, una propiedad del método.

La ganancia práctica es que la posterior contesta directamente las preguntas que se hacen. «¿Qué tan probable es que la tasa supere la nominal de 3 %?»: $P(p>0{,}03\mid y)=0{,}7775$. «¿Cuál es una cota superior creíble?»: el cuantil 0,95 de la posterior, $0{,}0543$, da el intervalo unilateral $(0;\ 0{,}0543)$ con 95 %. Ninguna de las dos frases tiene traducción directa al lenguaje de los intervalos de confianza, donde $p$ no tiene probabilidad.

*Diagrama: **El intervalo creíble como un área.** La posterior Beta(15, 385) con el 95 % central sombreado, de 0,0212 a 0,0582, y la línea de la tasa nominal 0,03: a su derecha queda el 77,75 % del área, la probabilidad posterior de que la tasa supere lo nominal.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#05-diagrama-1))

## Intervalo de colas iguales e intervalo de máxima densidad (HPD)

Hay infinitos intervalos con 95 %: basta elegir cuánto se deja fuera por la izquierda, $c\in[0;\ 0{,}05]$, y tomar $[q_c,\ q_{c+0{,}95}]$, con $q_u$ el cuantil $u$ de la posterior. Dos elecciones son las usuales.

**Definición 5.3** (intervalo de colas iguales). El **intervalo de colas iguales** (*equal-tailed interval*, ETI) de nivel $1-\alpha$ es $[q_{\alpha/2},\ q_{1-\alpha/2}]$: deja $\alpha/2$ de probabilidad posterior por cada lado.

**Definición 5.4** (región de máxima densidad posterior). La **región de máxima densidad posterior** (*highest posterior density region*, HPD) de nivel $1-\alpha$ es

$$
C_k=\{\theta:\ \pi(\theta\mid y)\ge k\},\tag{5.2}
$$

con $k$ el mayor número tal que $\Pi(C_k\mid y)\ge1-\alpha$. Cuando es un intervalo, se llama intervalo HPD o **intervalo de máxima densidad** (*highest density interval*, HDI, en ArviZ).

La idea es la de un nivel de agua: se baja una recta horizontal sobre la densidad hasta que lo que queda por encima encierra el 95 %. Todo punto de dentro es más creíble, en densidad, que cualquiera de fuera. Un contraejemplo de que los dos intervalos coincidan siempre: con un solo lote, una defectuosa en 50 y previa uniforme, la posterior es $\text{Beta}(2,50)$; el de colas iguales es $(0{,}0048;\ 0{,}1045)$ y su extremo izquierdo tiene densidad 9,65 contra 1,19 del derecho, así que hay valores fuera, cerca de 0,003, más creíbles que valores dentro, cerca de 0,10. El HPD es $(0{,}0009;\ 0{,}0901)$, un 10,5 % más corto.

*Diagrama: **Colas iguales contra HPD en una posterior asimétrica.** La posterior Beta(2, 50) con el corte horizontal que define el HPD: toca la curva en sus dos extremos. Debajo, las dos barras: colas iguales (0,0048; 0,1045) y HPD (0,0009; 0,0901), más corto porque no gasta probabilidad en la cola larga.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#05-diagrama-2))

**Teorema 5.5** (el HPD es el intervalo más corto). Sea la posterior continua y **unimodal** con densidad $f$ (creciente hasta la moda y decreciente después). Entre todos los intervalos $[a,b]$ con $\int_a^bf=1-\alpha$, el de menor longitud cumple $f(a)=f(b)$ y contiene a la moda, y coincide con el intervalo HPD.

La idea: si un extremo tiene más densidad que el otro, correr el intervalo hacia ese lado gana masa más rápido de lo que la pierde, y con la masa sobrante se puede acortar.

**Demostración · [Teorema 5.5](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#bay05-corto).** Sea $F$ la función de distribución de la posterior. Todo intervalo con masa $1-\alpha$ es $[a,b(a)]$ con $F(b(a))=F(a)+1-\alpha$, para $a$ en $[a_0,a_1]$, con $a_0=F^{-1}(0)$ el extremo inferior del soporte y $a_1=F^{-1}(\alpha)$. Derivando la identidad, $f(b)\,b'(a)=f(a)$, así que la longitud $L(a)=b(a)-a$ tiene derivada

$$
L'(a)=\frac{f(a)}{f(b(a))}-1=\frac{f(a)-f(b(a))}{f(b(a))}.
$$

Si $f(a)<f(b)$, $L$ decrece: conviene correr el intervalo a la derecha. Si $f(a)>f(b)$, $L$ crece: conviene correrlo a la izquierda. Falta ver que el signo cambia una sola vez. Sea $m$ la moda. Cuando $a$ crece, $b(a)$ también crece. Mientras $b(a)\le m$, los dos extremos están en la parte creciente y $f(a)<f(b)$; cuando $a\ge m$, los dos están en la decreciente y $f(a)>f(b)$. En el tramo intermedio, $a<m<b(a)$, la función $f(a)$ es creciente en $a$ y $f(b(a))$ es decreciente en $a$, así que $f(a)-f(b(a))$ es creciente y cruza el cero a lo sumo una vez. Entonces $L$ baja y luego sube, y su mínimo está donde $f(a)=f(b)$, con $a<m<b$ (si el cruce no ocurre, el mínimo está en un borde, como cuando la moda es 0 y el intervalo es $[0,q_{1-\alpha}]$).

Queda ver que ese intervalo es el HPD. Con $k=f(a)=f(b)$ y $f$ unimodal, $\{f\ge k\}=[a,b]$: dentro, la densidad está por encima de $k$ porque la moda está entre $a$ y $b$, y fuera está por debajo. Ese conjunto tiene masa $1-\alpha$, así que es el $C_k$ de [(5.2)](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#eq:bay05-hpd). $\blacksquare$

∎

En varias dimensiones el resultado se generaliza sin la unimodalidad: entre todos los conjuntos con masa $1-\alpha$, la región HPD es la de menor volumen. La demostración es la misma idea del nivel de agua: cambiar un poco de volumen donde la densidad está bajo $k$ por la misma masa donde está sobre $k$ siempre ahorra volumen.

*Diagrama: **La demostración y la región en dos tramos.** Izquierda: un intervalo del 80 % con un extremo alto y otro bajo; correrlo hacia el alto lo acorta, hasta que las dos densidades se igualan. Derecha: una posterior bimodal, mezcla de dos betas, cuya región HPD del 90 % son dos intervalos separados: el valle del medio queda fuera.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#05-diagrama-10))

La región HPD no siempre es un intervalo: con una posterior bimodal, que aparece con previas en mezcla ([cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html)) o con modelos mal identificados, la región puede ser una unión de intervalos, y está bien que lo sea: dice que los valores del valle son poco creíbles.

**Proposición 5.6** (invariancia del intervalo de colas iguales). Si $g$ es estrictamente creciente y $[q_{\alpha/2},q_{1-\alpha/2}]$ es el intervalo de colas iguales de $\theta$, entonces $[g(q_{\alpha/2}),g(q_{1-\alpha/2})]$ es el de colas iguales de $\eta=g(\theta)$. El HPD no tiene esta propiedad.

**Demostración · [Proposición 5.6](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#bay05-invariancia).** Como $g$ es creciente, $P(\eta\le g(q)\mid y)=P(\theta\le q\mid y)$, así que los cuantiles de $\eta$ son las imágenes de los de $\theta$. Para el HPD basta un contraejemplo: la densidad de $\eta$ es $\pi(g^{-1}(\eta)\mid y)\,|dg^{-1}/d\eta|$, y el jacobiano cambia qué puntos tienen densidad alta. Con la posterior Beta(15, 385), el HPD de $p$ es $(0{,}0199;\ 0{,}0564)$, mientras que el HPD de $\text{logit}\,p$, devuelto a la escala de $p$, es $(0{,}0217;\ 0{,}0593)$. $\blacksquare$

∎

Por eso hay quien prefiere el de colas iguales: se explica fácil, no depende de la parametrización y sus extremos son cuantiles, que salen con `ppf` en SciPy o con `qbeta` en R. El HPD gana cuando la posterior es muy asimétrica o multimodal, y es lo que calcula `az.hdi` de ArviZ. Con la posterior de la fábrica casi no hay diferencia: colas iguales $(0{,}0212;\ 0{,}0582)$, de largo 0,0370, y HPD $(0{,}0199;\ 0{,}0564)$, de largo 0,0365. El HPD deja 1,55 % a la izquierda y 3,45 % a la derecha.

> **Laboratorio interactivo: Sobre una posterior asimétrica, ajusta el intervalo de colas iguales y el HPD al mismo 95 % y compara sus longitudes**
>
> Elige los datos y la previa, y mueve «Probabilidad que dejas a la izquierda»: el intervalo $[q_c,\ q_{c+0{,}95}]$ siempre tiene 95 %. La primera gráfica marca la altura de la densidad en cada extremo; la segunda dibuja el largo del intervalo según $c$, con el punto de las colas iguales y el mínimo. Parte de un lote con una defectuosa en 50 y previa uniforme, busca el más corto a mano y compruébalo con «El más corto (HPD)». Luego carga la fábrica: con 300 celdas la posterior es casi simétrica y la curva del largo, casi plana.
>
> Todos los intervalos de la forma [cuantil c, cuantil c + 0,95] tienen el 95 % de la probabilidad. Mueve c y mira el largo: el más corto es aquel cuyos dos extremos tienen la misma densidad.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#05-lab-1

*Diagrama: **Cómo calcular un intervalo creíble.** Si la posterior tiene fórmula, cuantiles exactos para las colas y una minimización para el HPD; si solo hay muestras, cuantiles empíricos y la ventana más corta entre las muestras ordenadas. Si no es unimodal, la región HPD es una unión; si hay varios parámetros, una región conjunta.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#05-diagrama-3))

Con muestras $\theta^{(1)},\dots,\theta^{(S)}$ de la posterior, que es lo que dan los métodos del [cap. 7](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html), el HPD sale ordenando las muestras y buscando la ventana más corta que contiene $\lfloor0{,}95S\rfloor$ de ellas. Es una aproximación, consistente cuando $S$ crece, y es exactamente lo que hace `az.hdi`.

### Práctica (en la terminal): El HPD a partir de muestras de una gamma, con NumPy

Vas a calcular el intervalo más corto que contiene el 95 % de 100 000 muestras de varias gammas, entre ellas la posterior de las fallas, y compararlo con los cuantiles 2,5 % y 97,5 %. Trabaja en la carpeta `estadistica-bayesiana` del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html), con el entorno activado:

```
# Windows
cd $HOME\estadistica-bayesiana
.venv\Scripts\activate

# macOS y Linux
cd ~/estadistica-bayesiana
source .venv/bin/activate
```

1. Guarda este programa como `hpd_gamma.py` en la carpeta.

```
"""El intervalo más corto (HPD) a partir de muestras de una gamma, comparado con el de colas iguales.

Uso: python hpd_gamma.py   (en la carpeta estadistica-bayesiana, con el entorno activado)
"""
import numpy as np
import matplotlib.pyplot as plt
from scipy import stats
from celdas import cargar

rng = np.random.default_rng(2026)
S = 100_000

def hpd(muestras, nivel=0.95):
    """El intervalo más corto que contiene la fracción `nivel` de las muestras."""
    x = np.sort(muestras)
    k = int(np.floor(nivel * len(x)))      # cuántas muestras deja dentro cada intervalo candidato
    largos = x[k:] - x[:-k]                # todos los intervalos [x_i, x_{i+k}]
    i = np.argmin(largos)
    return x[i], x[i + k]

d = cargar("fallas")
forma, tasa = 5 + d.fallas.sum(), 2 + len(d)          # previa Gamma(5, 2) -> Gamma(132, 62)
casos = {"Gamma(132, 62): las 60 fallas": (forma, tasa),
         "Gamma(9, 3): solo el día 1": (5 + d.fallas.iloc[0], 3),
         "Gamma(2, 1)": (2, 1),
         "Gamma(1,2; 1)": (1.2, 1)}

fig, ejes = plt.subplots(2, 2, figsize=(10, 6.5))
print(f"{'posterior':32s} {'colas iguales':>18s} {'HPD':>18s}  HPD/colas  asimetría")
for (nombre, (a, b)), ax in zip(casos.items(), ejes.ravel()):
    m = rng.gamma(a, 1 / b, S)                         # NumPy usa forma y escala = 1/tasa
    lo, hi = np.quantile(m, [0.025, 0.975])
    h_lo, h_hi = hpd(m)
    asim = 2 / np.sqrt(a)                              # coeficiente de asimetría de la gamma
    print(f"{nombre:32s} ({lo:6.3f}; {hi:6.3f})  ({h_lo:6.3f}; {h_hi:6.3f})"
          f"   {(h_hi - h_lo) / (hi - lo):6.3f}     {asim:5.2f}")
    ax.hist(m, bins=120, density=True, color="0.8")
    xs = np.linspace(0, np.quantile(m, 0.999), 400)
    ax.plot(xs, stats.gamma(a, scale=1 / b).pdf(xs), color="C2")
    ax.axvspan(lo, hi, ymin=0, ymax=0.06, color="C0", label="colas iguales")
    ax.axvspan(h_lo, h_hi, ymin=0.08, ymax=0.14, color="C1", label="HPD")
    ax.set_title(nombre, fontsize=10)
ejes[0, 0].legend()
exacta = stats.gamma(forma, scale=1 / tasa)
print("Exacto con SciPy, Gamma(132, 62): colas",
      np.round(exacta.ppf([0.025, 0.975]), 4))
plt.tight_layout()
plt.savefig("hpd_gamma.png", dpi=120)
plt.show()
```

2. Ejecútalo:

```
python hpd_gamma.py
```

**Qué observar:** con las 60 fallas, la posterior Gamma(132, 62) es casi simétrica (asimetría 0,17): colas iguales (1,781; 2,507) y HPD (1,770; 2,493), con un cociente de largos de 0,996. Con solo el primer día, Gamma(9, 3), el cociente baja a 0,974; con Gamma(2, 1), a 0,883, y con Gamma(1,2; 1), cuya asimetría es 1,83, a 0,837: el HPD arranca en 0 y es 16 % más corto. Cuanto más asimétrica la posterior, más gana el HPD. Los cuantiles de las muestras coinciden con los exactos de SciPy, (1,7813; 2,5073), en la tercera cifra; `az.hdi(m, prob=0.95)` de ArviZ hace la misma búsqueda y da prácticamente el mismo HPD.

## Comparación con el intervalo de confianza: qué afirma cada uno (los intervalos clásicos están en Inferencia estadística)

Un **intervalo de confianza** (*confidence interval*) es un procedimiento $C(Y)$ con $P_\theta(\theta\in C(Y))\ge1-\alpha$ **para todo** $\theta$: la probabilidad es sobre la muestra $Y$, con $\theta$ fijo. Su construcción, por pivotes o por inversión de pruebas, está en [Inferencia, cap. 6](https://aaramirez.github.io/mate-inferencia/06-intervalos-de-confianza.html). Un intervalo creíble invierte los papeles: fija $y$ y reparte la probabilidad sobre $\theta$.

*Diagrama: **Qué afirma cada intervalo.** Izquierda: veinte intervalos de Clopper-Pearson de veinte muestras simuladas con $p=0{,}04$ fija; en esta tanda los veinte la cruzan, y la garantía es del método: a la larga, al menos 95 de cada 100. Derecha: una sola muestra y la posterior Beta(15, 385), con el 95 % de su área entre 0,0212 y 0,0582; la frase es sobre $p$.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#05-diagrama-5))

Con los 12 en 300 de la fábrica, los dos mundos dan números muy parecidos cuando la previa no informa: el creíble con previa uniforme, $(0{,}0232;\ 0{,}0686)$, y el de Jeffreys, $(0{,}0220;\ 0{,}0667)$, quedan cerca del de Wilson, $(0{,}0230;\ 0{,}0686)$, y del de Clopper-Pearson, $(0{,}0208;\ 0{,}0688)$. El de la previa de la fábrica, $(0{,}0212;\ 0{,}0582)$, es más angosto y está corrido hacia 0,03, porque suma la experiencia de 100 celdas a los datos. Con los primeros cuatro lotes, las 7 en 200 de Inferencia, la posterior es Beta(10, 290) y su intervalo, $(0{,}0162;\ 0{,}0564)$, frente al Clopper-Pearson $(0{,}0142;\ 0{,}0708)$ que se calculó allí.

*Diagrama: **Siete intervalos para 12 en 300.** Los creíbles (Beta(3, 97) con colas iguales y HPD, Jeffreys, uniforme) y los de confianza (Clopper-Pearson, Wilson, Wald) sobre el mismo eje. Los de previa no informativa se parecen a Wilson y Clopper-Pearson; el de la fábrica es más angosto; Wald está corrido a la izquierda.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#05-diagrama-4))

En un caso los dos coinciden exactamente.

**Proposición 5.7** (previa plana y media normal). Sean $y_1,\dots,y_n$ independientes $N(\mu,\sigma^2)$ con $\sigma$ conocida y previa plana $\pi(\mu)\propto1$. La posterior es $\mu\mid y\sim N(\bar y,\sigma^2/n)$ y el intervalo creíble de colas iguales es $\bar y\pm z_{\alpha/2}\,\sigma/\sqrt n$, idéntico al intervalo de confianza clásico.

**Demostración · [Proposición 5.7](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#bay05-normal).** La verosimilitud es $\prod_i\exp\{-(y_i-\mu)^2/(2\sigma^2)\}$. Como $\sum_i(y_i-\mu)^2=\sum_i(y_i-\bar y)^2+n(\bar y-\mu)^2$ y el primer término no depende de $\mu$, la verosimilitud es proporcional a $\exp\{-n(\mu-\bar y)^2/(2\sigma^2)\}$. Con previa constante, la posterior es proporcional a lo mismo, que es el núcleo de $N(\bar y,\sigma^2/n)$, integrable, así que la previa impropia da una posterior propia. Sus cuantiles 2,5 % y 97,5 % son $\bar y\mp z_{\alpha/2}\sigma/\sqrt n$. $\blacksquare$

∎

Con $\sigma$ desconocida y la previa $\pi(\mu,\sigma)\propto1/\sigma$ ([cap. 3](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html)), la marginal posterior de $\mu$ es una $t_{n-1}(\bar y,\ s/\sqrt n)$ y el intervalo creíble es el $t$ clásico. Coinciden los números, no la lectura.

¿Y la cobertura? Un intervalo creíble se puede mirar como un procedimiento más y preguntar con qué frecuencia contiene al $p$ verdadero. Como la binomial tiene $n+1$ resultados posibles, la cobertura en cada $p$ se calcula exacta, sumando $P_p(X=x)$ sobre los $x$ cuyo intervalo contiene a $p$. Con lotes de 50 celdas, el creíble con previa uniforme cubre 0,937 en $p=0{,}03$, 0,962 en $p=0{,}05$ y 0,970 en $p=0{,}10$; el de Jeffreys, 0,983, 0,885 y 0,942; Clopper-Pearson, 0,983, 0,988 y 0,970; Wald, 0,781, 0,920 y 0,879. Lawrence Brown, Tony Cai y Anirban DasGupta compararon en 2001 estas coberturas y recomendaron, para $n$ chico, el de Wilson o el creíble de Jeffreys [Brown et al., 2001]: el intervalo bayesiano con previa no informativa es también un buen intervalo de confianza.

La previa informativa cambia el balance. El creíble con Beta(3, 97) cubre 0,999 en $p=0{,}03$, donde la previa acierta, pero 0,384 en $p=0{,}10$ y 0,003 en $p=0{,}20$, donde se equivoca. No es un defecto: la posterior promete 95 % **dada la previa**, y si la fábrica cree de verdad lo que dice su previa, esa promesa se cumple en promedio sobre los $p$ que la previa considera. Lo que no promete es una garantía para cada $p$ fijo.

*Diagrama: **Cobertura frecuentista exacta con $n=50$.** Clopper-Pearson nunca baja de 0,95; los creíbles con previa uniforme y de Jeffreys oscilan alrededor de 0,95; el de Beta(3, 97) cubre casi todo cerca de 0,03 y casi nada lejos de ahí.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#05-diagrama-6))

> **Laboratorio interactivo: Cobertura con repeticiones: simula cien experimentos con semilla y cuenta cuántos intervalos creíbles y de confianza contienen el valor verdadero, con n pequeño y grande**
>
> Elige la proporción verdadera, el tamaño de cada experimento, la previa del creíble y el intervalo de confianza. Con semilla 2026 se simulan cien experimentos: arriba, sus cien intervalos creíbles; abajo, los cien de confianza con los mismos datos; los que no contienen a $p$ salen en anaranjado. La lectura cuenta los aciertos y da la cobertura exacta. «Repetir 10 000 veces» la estima por tandas y «Otra semilla» cambia el sorteo. Compara Wald con $n=20$ y con $n=300$, y la previa de la fábrica con $p=0{,}03$ y con $p=0{,}15$.
>
> Los dos intervalos de cada columna salen de los mismos datos. Prueba la previa de la fábrica con p = 0,03 y luego con p = 0,15: la cobertura frecuentista de un intervalo creíble depende de si la previa acierta.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#05-lab-3

## La aproximación de Laplace: la posterior como normal alrededor de la moda

Cuando la posterior no es conjugada, sus cuantiles no salen de una tabla. La aproximación más antigua, de Pierre-Simon Laplace (1774), reemplaza el logaritmo de la posterior por una parábola alrededor de su máximo, el máximo a posteriori (MAP, *maximum a posteriori*) del [cap. 4](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html).

**Proposición 5.8** (aproximación de Laplace). Sea $h(\theta)=\log\pi(\theta\mid y)$, salvo una constante, dos veces derivable, con máximo interior en $\hat\theta=\hat\theta_{\text{MAP}}$ y $H=-h''(\hat\theta)>0$. Entonces, cerca de $\hat\theta$,

$$
\pi(\theta\mid y)\approx N\bigl(\hat\theta,\ H^{-1}\bigr),\qquad\text{y en }d\text{ dimensiones}\qquad \pi(\theta\mid y)\approx N_d\bigl(\hat\theta,\ H^{-1}\bigr),\quad H=-\nabla^2h(\hat\theta).\tag{5.3}
$$

Además, si $h=n\,g$ con $g$ fija, suave y con máximo único e interior en $\hat\theta$, la integral de la posterior sin normalizar cumple

$$
\int e^{n g(\theta)}\,d\theta=e^{n g(\hat\theta)}\Bigl(\frac{2\pi}{n\,|g''(\hat\theta)|}\Bigr)^{1/2}\bigl(1+o(1)\bigr),\qquad n\to\infty .\tag{5.4}
$$

La idea: el desarrollo de Taylor de segundo orden de $h$ en su máximo no tiene término lineal, porque $h'(\hat\theta)=0$, y $e^{\text{parábola}}$ es una normal.

**Demostración · [Proposición 5.8](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#bay05-laplace).** **La forma normal.** Por Taylor, $h(\theta)=h(\hat\theta)+h'(\hat\theta)(\theta-\hat\theta)+\tfrac12h''(\hat\theta)(\theta-\hat\theta)^2+R(\theta)$, con $R(\theta)=O(|\theta-\hat\theta|^3)$ si $h'''$ es acotada cerca de $\hat\theta$. Como $\hat\theta$ es un máximo interior, $h'(\hat\theta)=0$, y queda $\pi(\theta\mid y)\propto\exp\{-\tfrac12H(\theta-\hat\theta)^2+R(\theta)\}$. Sin el resto, es el núcleo de $N(\hat\theta,H^{-1})$. En $d$ dimensiones el mismo desarrollo con el gradiente nulo y la matriz hessiana da $\exp\{-\tfrac12(\theta-\hat\theta)^\top H(\theta-\hat\theta)\}$.

**La integral.** Escribe $c=|g''(\hat\theta)|>0$ y fija $\varepsilon>0$ chico tal que, en $|\theta-\hat\theta|<\delta$, $|g''(\theta)-g''(\hat\theta)|<\varepsilon$. Por Taylor con resto de Lagrange, en ese entorno $g(\theta)-g(\hat\theta)=\tfrac12g''(\xi)(\theta-\hat\theta)^2$ está entre $-\tfrac12(c\pm\varepsilon)(\theta-\hat\theta)^2$. Con el cambio $u=\sqrt n(\theta-\hat\theta)$,

$$
\int_{|\theta-\hat\theta|<\delta}e^{n(g(\theta)-g(\hat\theta))}d\theta\ \text{ está entre }\ \frac1{\sqrt n}\int_{|u|<\delta\sqrt n}e^{-\frac12(c\pm\varepsilon)u^2}du,
$$

y las dos cotas, multiplicadas por $\sqrt n$, tienden a $\sqrt{2\pi/(c\pm\varepsilon)}$. Fuera del entorno, como el máximo es único y $g$ es continua con $g\to-\infty$ o acotada lejos de $\hat\theta$ (lo que pide que la integral exista para algún $n_0$), hay $\eta>0$ con $g(\theta)\le g(\hat\theta)-\eta$, y entonces $\int_{|\theta-\hat\theta|\ge\delta}e^{n(g-g(\hat\theta))}\le e^{-(n-n_0)\eta}\int e^{n_0(g-g(\hat\theta))}$, que es $o(1/\sqrt n)$. Juntando, $\sqrt n\,e^{-ng(\hat\theta)}\int e^{ng}$ queda entre $\sqrt{2\pi/(c+\varepsilon)}$ y $\sqrt{2\pi/(c-\varepsilon)}$ para $n$ grande, y como $\varepsilon$ es arbitrario, tiende a $\sqrt{2\pi/c}$, que es [(5.4)](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#eq:bay05-laplace-int). $\blacksquare$

∎

La fórmula [(5.4)](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#eq:bay05-laplace-int) es la que el [cap. 6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html) usa para deducir el criterio de información bayesiano (BIC, *Bayesian information criterion*): aproxima la **constante** de la posterior, no solo su forma.

**Ejemplo 5.9** (Laplace para la posterior de la fábrica). Para $\text{Beta}(a,b)$, $h(p)=(a-1)\log p+(b-1)\log(1-p)$, la moda es $\hat p=(a-1)/(a+b-2)$ y $H=(a-1)/\hat p^2+(b-1)/(1-\hat p)^2$. Con Beta(15, 385): $\hat p=14/398=0{,}0352$ y $H^{-1/2}=0{,}0092$, cerca de la desviación exacta 0,0095. El intervalo de Laplace es $(0{,}0171;\ 0{,}0533)$, frente al exacto $(0{,}0212;\ 0{,}0582)$: corrido a la izquierda, porque centra en la moda una distribución con cola derecha. Las colas son lo peor: $P(p>0{,}06\mid y)$ es 0,0177 con la beta y 0,0036 con Laplace, casi cinco veces menos; $P(p>0{,}07)$, 0,0022 contra 0,00008.

Con pocos datos es peor. Para la regla de parada del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html), 3 defectuosas en 60 con previa uniforme, la posterior es Beta(4, 58), con moda 0,05 y $H^{-1/2}=0{,}0281$: la normal pone el 3,8 % de su masa en $p<0$, que es imposible. La cura es aproximar en una escala donde la posterior sea más simétrica: en $\eta=\text{logit}\,p$, la densidad es proporcional a $p^a(1-p)^b$ (el jacobiano suma uno a cada exponente), su moda es $\hat\eta=\log(a/b)$ y $H^{-1}=1/a+1/b$. Para Beta(15, 385) da $(0{,}0227;\ 0{,}0613)$ de vuelta en $p$, sin masa fuera de $(0,1)$.

*Diagrama: **Laplace para Beta(4, 58).** Arriba, el logaritmo de la densidad y su parábola de Taylor en la moda: coinciden cerca y se separan en las colas. Abajo, las densidades: la normal es simétrica, pone 3,8 % de su masa en $p<0$ y adelgaza la cola derecha.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#05-diagrama-7))

> **Laboratorio interactivo: Aproximación de Laplace: mueve los datos y compara la normal centrada en la moda con la posterior exacta, sobre todo en las colas**
>
> Mueve las defectuosas y las celdas, y elige la previa y la escala de la aproximación. La primera gráfica superpone la posterior exacta y la de Laplace, con la masa imposible en $p<0$ sombreada; la segunda las dibuja en escala logarítmica, donde se ven las colas: la normal cae como una parábola y la beta, más despacio. La lectura compara los intervalos y cuánto deja la aproximación por encima del cuantil 97,5 % exacto. Prueba «Ninguna defectuosa»: la moda está en el borde y la aproximación en $p$ ni siquiera existe; en logit, sí.
>
> La aproximación es una parábola en el logaritmo de la densidad. Con pocos datos o con p cerca de 0 la posterior se tuerce y la normal se equivoca en las colas; en la escala logit la posterior es más simétrica y la aproximación mejora.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#05-lab-4

## El teorema de Bernstein-von Mises: con muchos datos, la previa se olvida

En el laboratorio de la sección anterior se ve que, con más celdas, la posterior se vuelve una campana. No es una casualidad de la beta: es un teorema. Se enuncia aquí con sus hipótesis; la demostración completa está en el capítulo 10 de van der Vaart [van der Vaart, 1998].

**Teorema 5.10** (Bernstein-von Mises). Sean $Y_1,\dots,Y_n$ independientes con densidad $p(y\mid\theta)$, $\theta\in\Theta\subseteq\mathbb R^d$, y supón que el valor verdadero $\theta_0$ es un punto **interior** de $\Theta$; que el modelo es **regular** en $\theta_0$ (diferenciable en media cuadrática, con información de Fisher $I(\theta_0)$ definida positiva: [Inferencia, cap. 3](https://aaramirez.github.io/mate-inferencia/03-metodos-de-estimacion.html)); que es **identificable**, en el sentido de que existen pruebas que separan $\theta_0$ de $\{\|\theta-\theta_0\|\ge\varepsilon\}$ con potencia que tiende a 1, y que la previa tiene densidad **continua y positiva** en $\theta_0$. Entonces, con $\hat\theta_n$ un estimador eficiente (por ejemplo, el de máxima verosimilitud),

$$
\Bigl\|\ \Pi(\cdot\mid Y_1,\dots,Y_n)\ -\ N_d\bigl(\hat\theta_n,\ \tfrac1nI(\theta_0)^{-1}\bigr)\Bigr\|_{\text{TV}}\ \longrightarrow\ 0\tag{5.5}
$$

en probabilidad bajo $\theta_0$, donde $\|\cdot\|_{\text{TV}}$ es la distancia de variación total.

La idea: la log-verosimilitud crece como $n$ y la log-previa no cambia; cerca de $\theta_0$, la primera es aproximadamente una parábola de curvatura $nI(\theta_0)$ centrada en el estimador de máxima verosimilitud (EMV, *maximum likelihood estimator*), con normalidad asintótica local, y la previa, continua, es casi constante en un entorno de ancho $1/\sqrt n$. El nombre viene de Serguéi Bernstein (1917) y Richard von Mises (1931); la versión moderna con estas hipótesis es de Lucien Le Cam.

**Corolario 5.11** (los creíbles son asintóticamente de confianza). Bajo las hipótesis del teorema, el intervalo creíble de colas iguales para una coordenada $\theta_j$ difiere de $\hat\theta_{n,j}\pm z_{\alpha/2}\sqrt{[I(\theta_0)^{-1}]_{jj}/n}$ en $o_P(1/\sqrt n)$, y su cobertura frecuentista tiende a $1-\alpha$.

**Demostración · [Corolario 5.11](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#bay05-bvm-cob).** La distancia de variación total acota la diferencia entre las probabilidades de cualquier conjunto, así que las funciones de distribución marginales de la posterior y de la normal difieren uniformemente en $o_P(1)$. Como la normal límite tiene densidad acotada inferiormente cerca de sus cuantiles, en la escala $\sqrt n(\theta_j-\hat\theta_{n,j})$ sus cuantiles se mueven en $o_P(1)$, es decir, los de $\theta_j$ en $o_P(1/\sqrt n)$. El intervalo de Wald basado en $\hat\theta_n$ tiene cobertura que tiende a $1-\alpha$ por la normalidad asintótica del EMV, y un cambio de $o_P(1/\sqrt n)$ en los extremos no cambia ese límite (lema de Slutsky). $\blacksquare$

∎

Con la fábrica y $\hat p=0{,}04$ fija, tres previas muy distintas, la de la fábrica Beta(3, 97), la uniforme y una pesimista Beta(20, 80) de media 0,20, dan medias posteriores 0,0333, 0,0577 y 0,1467 con 50 celdas; 0,0375, 0,0430 y 0,0800 con 300, y 0,0397, 0,0403 y 0,0452 con 3000. Con 3000 celdas los tres intervalos y el de Wald, $(0{,}0330;\ 0{,}0470)$, casi se superponen. La pesimista es la que más tarda: pesa como 100 celdas que vieron 20 defectuosas, y hay que juntar muchas más para que se diluya.

*Diagrama: **Bernstein-von Mises en tres paneles.** Con $\hat p=0{,}04$ y 50, 300 y 3000 celdas, las posteriores de tres previas y la normal $N(\hat p,\hat p(1-\hat p)/n)$. Con 50 están separadas; con 3000 son casi una sola curva.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#05-diagrama-8))

Las hipótesis no son decoración. El teorema **falla** si $\theta_0$ está en el borde (una tasa de defectos exactamente 0, una varianza de un efecto aleatorio igual a 0, como en el [cap. 11](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html)); si el modelo no es identificable (dos parámetros que solo entran sumados); si la previa da probabilidad cero a un entorno de $\theta_0$; si la dimensión crece con $n$, como en los modelos con un parámetro por planta, y en modelos no paramétricos, donde Diaconis y Freedman (1986) mostraron posteriores inconsistentes. Y es asintótico: no dice cuántos datos bastan. La consistencia de la posterior, que la posterior se concentre en $\theta_0$ (Doob, Schwartz), es la base y está en el [cap. 4](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html).

> **Laboratorio interactivo: Aumenta n y mira cómo la posterior se vuelve normal y su intervalo coincide con el de confianza**
>
> Mueve el número de celdas (en escala logarítmica, de 10 a 10 000) y la proporción observada, y elige la previa. La gráfica dibuja la previa a escala, la posterior y la normal de Bernstein-von Mises, y debajo tres barras: el intervalo creíble, Clopper-Pearson y Wald. La lectura da la distancia de variación total entre la posterior y la normal y cuánto se separan los extremos del creíble y del de confianza. Pulsa «Multiplicar n por 10» varias veces con la previa pesimista.
>
> Con n chico la previa manda y el intervalo creíble se separa del de confianza; al multiplicar n por 10 la posterior se angosta como 1/√n, se vuelve simétrica y su intervalo se pega a los clásicos. Prueba la previa pesimista: necesita más datos para olvidarse.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#05-lab-2

## Regiones creíbles en varias dimensiones

Con dos o más parámetros, la pregunta «¿qué valores son creíbles?» es sobre pares, no sobre cada coordenada por separado. Un rectángulo hecho con dos intervalos marginales del 95 % tiene, en general, **menos** de 95 % de probabilidad conjunta, y deja fuera zonas creíbles mientras acepta esquinas que no lo son.

**Proposición 5.12** (región HPD de una posterior normal). Si $\theta\mid y\sim N_d(m,\Sigma)$ con $\Sigma$ definida positiva, la región HPD de nivel $1-\alpha$ es el elipsoide

$$
C=\bigl\{\theta:\ (\theta-m)^\top\Sigma^{-1}(\theta-m)\le\chi^2_{d;\,\alpha}\bigr\},\tag{5.6}
$$

con $\chi^2_{d;\alpha}$ el cuantil que deja $\alpha$ a la derecha de la $\chi^2_d$. Para $d=2$ y 95 %, $\chi^2_{2;0{,}05}=5{,}991$.

**Demostración · [Proposición 5.12](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#bay05-elipse).** La densidad normal es una función decreciente de $Q(\theta)=(\theta-m)^\top\Sigma^{-1}(\theta-m)$, así que $\{\pi\ge k\}=\{Q\le c\}$ para algún $c$: las regiones HPD son elipsoides de este tipo. Falta la probabilidad. Sea $\Sigma=LL^\top$ (Cholesky) y $Z=L^{-1}(\theta-m)$. Entonces $Z\sim N_d(0,I)$ y $Q=Z^\top L^\top\Sigma^{-1}LZ=Z^\top Z=\sum_jZ_j^2\sim\chi^2_d$ ([Probabilidad, cap. 14](https://aaramirez.github.io/mate-probabilidad/14-normal-multivariante.html)). Así, $P(Q\le\chi^2_{d;\alpha})=1-\alpha$. $\blacksquare$

∎

**Ejemplo 5.13** (los coeficientes de la regresión). El conjunto `regresion` tiene 30 baterías con su temperatura de uso, sus ciclos previos (en cientos) y su autonomía. Con previa plana para los coeficientes y $\pi(\sigma)\propto1/\sigma$, la posterior de los coeficientes es una $t$ multivariada centrada en los de mínimos cuadrados ([cap. 8](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html)); para la temperatura y los ciclos, el centro es $(-0{,}0531;\ -0{,}1549)$ y la correlación posterior, $-0{,}21$. Los intervalos marginales del 95 % son $(-0{,}0738;\ -0{,}0324)$ y $(-0{,}2509;\ -0{,}0589)$. La región conjunta del 95 % es la elipse con $2F_{2,27;0{,}05}=6{,}71$ en lugar de 5,99, porque la $t$ tiene colas más gruesas que la normal; es la misma región de confianza de [Modelos lineales, cap. 5](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html). Si se usara la normal, el rectángulo de los dos intervalos marginales tendría probabilidad conjunta 0,904, no 0,95; con correlación 0,9 sería 0,930, pero la elipse ocuparía apenas un poco más de la mitad del área del rectángulo. El punto verdadero de la simulación, $(-0{,}045;\ -0{,}18)$, cae dentro.

*Diagrama: **La elipse y el rectángulo.** La región creíble del 95 % para los coeficientes de temperatura y ciclos, con el rectángulo de los dos intervalos marginales encima. Las esquinas del rectángulo quedan fuera de la elipse; la elipse tiene zonas fuera del rectángulo. El punto verdadero cae dentro de las dos.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#05-diagrama-9))

Si se necesitan intervalos para cada coordenada con una garantía conjunta, la salida simple es la de Bonferroni: intervalos marginales de nivel $1-\alpha/d$, cuyo rectángulo tiene al menos $1-\alpha$ (en el ejemplo, 97,5 % cada uno da 0,951 conjunto). Con muestras de Monte Carlo por cadenas de Markov (MCMC, *Markov chain Monte Carlo*), las regiones conjuntas se dibujan como contornos de densidad estimada (en ArviZ, con `az.plot_pair`) y, para muchas dimensiones, se reportan los intervalos marginales sabiendo lo que no dicen.

> **Laboratorio interactivo: Región creíble en dos dimensiones: mueve la correlación de una posterior bivariada y mira la elipse del 95 % frente al rectángulo de los dos intervalos marginales**
>
> Mueve la correlación de una posterior normal bivariada en unidades de desviación estándar. La gráfica dibuja 2000 muestras con semilla 2026, la elipse del 95 % y el rectángulo de los dos intervalos marginales del 95 % (o los de Bonferroni). La lectura da la probabilidad exacta del rectángulo, las fracciones de muestras dentro de cada región y sus áreas. Toca la gráfica para poner un punto de prueba: con $\rho=0{,}9$, una esquina como $(1{,}9;\ -1{,}9)$ está dentro del rectángulo y muy lejos de la elipse.
>
> Toca o haz clic en la gráfica para poner un punto de prueba: la lectura dice si es creíble según la elipse y según el rectángulo. Con ρ fuerte, las esquinas del rectángulo son valores casi imposibles que el rectángulo acepta.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#05-lab-5

> **En la práctica.** **Intervalos creíbles en los programas de hoy.** ArviZ calcula el HDI de las muestras (`az.hdi`) y el intervalo de colas iguales (`az.eti`); desde su versión 1, `az.summary` reporta por omisión el de colas iguales del 89 %. Stan y `cmdstanpy` dan cuantiles. Las plataformas de pruebas A/B bayesianas reportan, en lugar de un valor p, la probabilidad posterior de que la variante B supere a la A y un intervalo creíble de la diferencia. En confiabilidad, el «límite superior de confianza» de una tasa de falla con cero fallas observadas tiene su versión bayesiana: el cuantil 0,95 de la posterior gamma o beta, que con una previa de fábrica aprovecha la experiencia de otros lotes. La aproximación de Laplace vive en INLA (*integrated nested Laplace approximation*), el método de R-INLA para modelos latentes gaussianos, y en la aproximación de Laplace de `cmdstanpy` (`laplace_sample`); la escala logit para proporciones, en todos los modelos logísticos del [cap. 10](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html).

## Ejercicios

**Ejercicio 5.1** ★☆☆. Con la posterior Beta(15, 385), ¿qué intervalo unilateral creíble del 99 % da una cota superior para la tasa de defectuosas? ¿Cómo se lo dirías a la jefatura?

**Pista.** Es el cuantil 0,99 de la posterior: `scipy.stats.beta(15, 385).ppf(0.99)`.

**Solución.** $q_{0{,}99}=0{,}0629$, así que $P(p\le0{,}0629\mid y)=0{,}99$. «Con lo que sabíamos y lo que vimos en los seis lotes, la tasa de defectuosas es menor que 6,3 % con probabilidad 99 %.»

**Ejercicio 5.2** ★☆☆. Para una posterior $\text{Beta}(1,b)$ con $b>1$, que sale con previa uniforme y ninguna defectuosa en $b-1$ celdas, demuestra que el HPD del 95 % es $[0,\ 1-0{,}05^{1/b}]$ y calcúlalo para 50 celdas.

**Pista.** La densidad $b(1-p)^{b-1}$ es decreciente: el HPD empieza en 0. La función de distribución es $1-(1-p)^b$.

**Solución.** Como la densidad decrece, $\{f\ge k\}=[0,c]$ y se pide $1-(1-c)^b=0{,}95$, es decir, $c=1-0{,}05^{1/b}$. Con 50 celdas y ninguna defectuosa, $b=51$ y $c=1-0{,}05^{1/51}=0{,}0570$. Es la versión bayesiana de la «regla de tres» de los ingenieros, $3/n=0{,}06$.

**Ejercicio 5.3** ★★☆. La posterior de las fallas es Gamma(132, 62). Calcula su moda, la desviación de Laplace $H^{-1/2}$ y el intervalo de Laplace del 95 %, y compáralo con el de colas iguales (1,7813; 2,5073).

**Pista.** $h(\lambda)=131\log\lambda-62\lambda$; $h''(\lambda)=-131/\lambda^2$.

**Solución.** La moda es $131/62=2{,}1129$ y $H=131/2{,}1129^2=29{,}34$, así que $H^{-1/2}=0{,}1846$. El intervalo es $2{,}1129\pm1{,}96\cdot0{,}1846=(1{,}751;\ 2{,}475)$: corrido a la izquierda del exacto, como en la beta, pero poco, porque con forma 132 la gamma es casi simétrica.

**Ejercicio 5.4** ★★☆. Demuestra que, para una posterior simétrica y unimodal, el intervalo de colas iguales y el HPD coinciden.

**Pista.** Usa el teorema del intervalo más corto y la simetría alrededor de la moda.

**Solución.** Si $f(m+t)=f(m-t)$, el intervalo de colas iguales es $[m-c,m+c]$ con el mismo $c$ a cada lado, por simetría de las colas. Sus extremos tienen la misma densidad, $f(m-c)=f(m+c)$, y por el [Teorema 5.5](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#bay05-corto) el único intervalo con masa $1-\alpha$ y extremos de igual densidad es el HPD.

**Ejercicio 5.5** ★★☆. Con la previa de la fábrica y solo los cuatro primeros lotes, la posterior es Beta(10, 290). Calcula $P(p>0{,}03\mid y)$ y el intervalo de colas iguales, y compáralo con el Clopper-Pearson (0,0142; 0,0708) de Inferencia. ¿Por qué el creíble es más angosto?

**Pista**

`stats.beta(10, 290).sf(0.03)` y `.ppf([0.025, 0.975])`.

**Solución.** $P(p>0{,}03\mid y)=0{,}59$ y el intervalo es $(0{,}0162;\ 0{,}0564)$, de largo 0,040 frente a 0,057. Es más angosto porque la previa aporta el equivalente de 100 celdas más con una tasa de 3 %, y además tira de los extremos hacia 0,03; Clopper-Pearson, en cambio, es conservador por construcción.

**Ejercicio 5.6** ★★☆. Calcula la cobertura frecuentista exacta del intervalo creíble con previa uniforme cuando $n=2$ y $p=0{,}5$.

**Pista.** Hay tres resultados posibles, $x=0,1,2$, con posteriores Beta(1, 3), Beta(2, 2) y Beta(3, 1). Mira cuáles contienen a 0,5.

**Solución.** Beta(1, 3) tiene cuantil 0,975 igual a $1-0{,}025^{1/3}=0{,}708$, así que su intervalo $(0{,}0084;\ 0{,}708)$ contiene a 0,5; por simetría, también el de Beta(3, 1); y Beta(2, 2), simétrica en 0,5, también. La cobertura es $1$: con tan pocos datos, el creíble es tan ancho que cubre siempre en $p=0{,}5$.

**Ejercicio 5.7** ★★★. Demuestra que si $\theta\mid y\sim N_2(m,\Sigma)$ con correlación $\rho$, el rectángulo formado por los intervalos marginales $m_j\pm z\sigma_j$ tiene probabilidad $\int_{-z}^{z}\varphi(u)\bigl[\Phi\bigl(\tfrac{z-\rho u}{\sqrt{1-\rho^2}}\bigr)-\Phi\bigl(\tfrac{-z-\rho u}{\sqrt{1-\rho^2}}\bigr)\bigr]du$, y que con $\rho=0$ vale $(1-\alpha)^2$.

**Pista.** Estandariza y escribe $Z_2=\rho Z_1+\sqrt{1-\rho^2}\,W$ con $W$ independiente de $Z_1$.

**Solución.** Con $Z_j=(\theta_j-m_j)/\sigma_j$, el par $(Z_1,Z_2)$ es normal estándar con correlación $\rho$, y $Z_2=\rho Z_1+\sqrt{1-\rho^2}W$. Condicionando en $Z_1=u$, $P(|Z_2|\le z\mid u)=P\bigl(\tfrac{-z-\rho u}{\sqrt{1-\rho^2}}\le W\le\tfrac{z-\rho u}{\sqrt{1-\rho^2}}\bigr)$; integrando contra $\varphi(u)$ en $|u|\le z$ sale la fórmula. Con $\rho=0$ el corchete es $P(|W|\le z)=1-\alpha$ y la integral de $\varphi$ también, así que el producto es $(1-\alpha)^2=0{,}9025$ para 95 %.

**Ejercicio 5.8** ★★★. Demuestra que los extremos $\ell<u$ del HPD de una posterior $\text{Gamma}(a,b)$ con $a>1$ cumplen $(a-1)\log(u/\ell)=b\,(u-\ell)$, y verifica la igualdad con el HPD de la posterior de las fallas, $(1{,}7712;\ 2{,}4959)$.

**Pista.** Por el [Teorema 5.5](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#bay05-corto), $f(\ell)=f(u)$ con $f(\lambda)\propto\lambda^{a-1}e^{-b\lambda}$. Toma logaritmos.

**Solución.** La gamma con $a>1$ es unimodal, así que el HPD cumple $\ell^{a-1}e^{-b\ell}=u^{a-1}e^{-bu}$; tomando logaritmos, $(a-1)(\log u-\log\ell)=b(u-\ell)$. Junto con $F(u)-F(\ell)=0{,}95$, son dos ecuaciones para dos incógnitas. Con $a=132$ y $b=62$: $131\log(2{,}4959/1{,}7712)=131\cdot0{,}3430=44{,}93$ y $62\cdot0{,}7247=44{,}93$.

## Con la IA

### Prompt para la IA: ¿Creíble o de confianza?

```
Te voy a pasar un informe con un intervalo del 95 % para una tasa (de defectos, de conversión, de abandono). Dime si es un intervalo creíble o de confianza por cómo está construido, reescribe la frase de conclusión para que diga exactamente lo que ese intervalo afirma, y dime qué previa haría falta para que el número fuera un intervalo creíble con previa no informativa.
```

### Prompt para la IA: Revisa mi demostración del intervalo más corto

```
Te voy a pasar mi demostración de que el HPD es el intervalo más corto para una posterior unimodal. Revisa la derivada de la longitud, el argumento de que el signo cambia una sola vez y por qué el intervalo encontrado es el conjunto de nivel de la densidad. Señala el primer paso que falla sin darme la demostración completa.
```

## La idea clave

Un intervalo creíble es un conjunto con probabilidad posterior $1-\alpha$, y por eso se lee como se quisiera leer uno de confianza: la tasa de defectuosas de la fábrica está entre 0,0212 y 0,0582 con probabilidad 0,95, dados la previa y los seis lotes. Entre todos los intervalos con esa probabilidad, el de colas iguales es invariante y fácil de explicar, y el HPD es el más corto, porque sus extremos tienen la misma densidad. Con previa no informativa, los creíbles son buenos intervalos de confianza; con previa informativa, ganan precisión donde la previa acierta y pierden cobertura donde no. La aproximación de Laplace pone una normal en la moda, buena en el centro y mala en las colas, y el teorema de Bernstein-von Mises dice que, en modelos regulares y con muchos datos, la posterior es esa normal y la previa se olvida. En varias dimensiones, la región es una elipse, no el rectángulo de los marginales. **Un intervalo creíble dice dónde está el parámetro con cierta probabilidad, dado lo observado.**

## Pruébate

### Pruébate

- **¿Qué tiene probabilidad 0,95 en un intervalo creíble y qué en uno de confianza?**
  Respuesta: En el creíble, el parámetro, con los datos fijos; en el de confianza, el procedimiento, con el parámetro fijo y la muestra al azar.
- **¿Qué propiedad tienen los dos extremos de un intervalo HPD de una posterior unimodal?**
  Respuesta: La misma densidad posterior.
- **¿Cuál de los dos intervalos, colas iguales o HPD, se conserva al cambiar de parámetro con una función creciente?**
  Respuesta: El de colas iguales, porque sus extremos son cuantiles.
- **¿Por qué la aproximación de Laplace de Beta(4, 58) pone masa en $p<0$?**
  Respuesta: Porque es una normal simétrica centrada en la moda 0,05 con desviación 0,028, y la beta está pegada a 0 con una cola derecha larga.
- **¿Qué hipótesis del teorema de Bernstein-von Mises falla si la tasa verdadera es exactamente 0?**
  Respuesta: Que el valor verdadero sea un punto interior del espacio de parámetros.
- **¿Qué probabilidad conjunta tiene el rectángulo de dos intervalos marginales del 95 % si los parámetros son independientes?**
  Respuesta: $0{,}95^2=0{,}9025$.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es una previa de concordancia (*probability matching prior*) y qué mostraron Welch y Peers en 1963 sobre la previa de Jeffreys y la cobertura de los intervalos unilaterales?
   Pista: busca «probability matching priors Welch Peers 1963».
2. ¿Qué es la distancia de variación total entre dos distribuciones y por qué es la que usa el teorema de Bernstein-von Mises?
   Pista: busca «total variation distance probability measures».
3. ¿Por qué Kruschke propone comparar el intervalo creíble con una región de equivalencia práctica (ROPE, *region of practical equivalence*) para decidir con intervalos creíbles?
   Pista: busca «Kruschke HDI region of practical equivalence».
4. ¿Qué son las bandas creíbles simultáneas para una curva, por ejemplo la media de una regresión en todas las temperaturas a la vez?
   Pista: busca «simultaneous credible bands Bayesian regression».
5. ¿Cómo funciona INLA y para qué modelos fue diseñada?
   Pista: busca «INLA Rue Martino Chopin 2009 latent Gaussian models».

## Para saber más

### Para saber más

- [Credible interval](https://en.wikipedia.org/wiki/Credible_interval) · intervalos creíbles, colas iguales y HPD, en inglés
- [Bernstein–von Mises theorem](https://en.wikipedia.org/wiki/Bernstein%E2%80%93von_Mises_theorem) · el enunciado y su historia, en inglés
- [Laplace's method](https://en.wikipedia.org/wiki/Laplace%27s_method) · el método de Laplace para integrales, en inglés
- [Interval estimation for a binomial proportion (Brown, Cai y DasGupta, 2001)](https://projecteuclid.org/journals/statistical-science/volume-16/issue-2/Interval-Estimation-for-a-Binomial-Proportion/10.1214/ss/1009213286.full) · la comparación de coberturas de Wald, Wilson, Clopper-Pearson y Jeffreys, en inglés
- [arviz.hdi](https://python.arviz.org/projects/stats/en/latest/api/generated/arviz_stats.hdi.html) · el intervalo de máxima densidad en ArviZ, en inglés
- [The Bernstein-von Mises theorem under misspecification (Kleijn y van der Vaart, 2012)](https://projecteuclid.org/journals/electronic-journal-of-statistics/volume-6/issue-none/The-Bernstein-Von-Mises-theorem-under-misspecification/10.1214/12-EJS675.full) · el teorema demostrado con detalle, incluso cuando el modelo está mal especificado, en inglés
