---
titulo: "Estimación paramétrica bayesiana y teoría de la decisión"
curso: "Estadística bayesiana"
posicion: "Capítulo 04 de 13"
url: https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
---

# Estimación paramétrica bayesiana y teoría de la decisión

*La fábrica tiene la posterior Beta(15, 385) para su tasa de celdas defectuosas y tiene que reportar un número para la reserva de garantías. ¿La media, 0,0375? ¿La moda, 0,0352? Si quedarse corto con la reserva cuesta cuatro veces más que pasarse, la respuesta correcta es el cuantil 0,8: 0,0452. Este capítulo convierte la estimación en una decisión: define la pérdida, el riesgo frecuentista y el riesgo de Bayes, demuestra qué estimador minimiza cada pérdida, muestra que el MAP es máxima verosimilitud penalizada, prueba que los estimadores de Bayes son admisibles, cuenta la paradoja de Stein con las veinte plantas y termina con la consistencia: con suficientes datos, la posterior encuentra la verdad, si la previa no la excluyó.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html.

El material de Matemática está en proceso de curado: puede tener errores.

La posterior del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html) es toda la información sobre $\theta$, pero las decisiones piden un número: cuántas celdas de repuesto comprar, qué tasa poner en el contrato, cuánto reservar para garantías. Este capítulo responde cuál número, y la respuesta depende de cuánto cuesta equivocarse de cada lado. Es la teoría de la decisión de Abraham Wald (1950), en su versión bayesiana.

## Funciones de pérdida, riesgo frecuentista y riesgo de Bayes

> **Imagínalo así.** Una panadería decide cuántos panes hornear mañana. Si hornea de más, pierde el costo de la harina de los que sobran; si hornea de menos, pierde la venta y el cliente se va a otra panadería, que cuesta más. Aunque su mejor pronóstico de la demanda sea 100, conviene hornear algo más de 100. El pronóstico no cambió: cambió la decisión, porque los dos errores no cuestan lo mismo.

**Observación 4.1** (La fábrica). Celdas Ejemplo, la fábrica ficticia de celdas de ion de litio de Inferencia estadística, tiene la posterior $\text{Beta}(15,385)$ para su proporción de celdas defectuosas $p$, después de 12 defectuosas en 300 con la previa $\text{Beta}(3,97)$ ([cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html)). Con esa tasa calcula la reserva para garantías: si la subestima, paga reemplazos no presupuestados y multas, y si la sobrestima, inmoviliza dinero. Su área de finanzas estima que **subestimar cuesta 4 veces más que sobrestimar**. También usa las 20 baterías de autonomía y las veinte plantas de la red. Los datos son ficticios y salen de `celdas.py` con semilla 2026.

**Definición 4.2** (pérdida, riesgo y riesgo de Bayes). Una **función de pérdida** (*loss function*) $\mathcal L(\theta,a)\ge0$ dice cuánto cuesta tomar la acción $a$ si el valor verdadero es $\theta$. Un **estimador** o regla de decisión $\delta$ asigna una acción $\delta(y)$ a cada muestra posible. Su **riesgo frecuentista** (*frequentist risk*) es la pérdida promedio sobre las muestras, con $\theta$ fijo:

$$
R(\theta,\delta)=E_\theta\bigl[\mathcal L(\theta,\delta(Y))\bigr]=\int\mathcal L(\theta,\delta(y))\,p(y\mid\theta)\,dy .
$$

Dada una previa $\pi$, el **riesgo de Bayes** (*Bayes risk*) es $r(\pi,\delta)=\int R(\theta,\delta)\,\pi(\theta)\,d\theta$, y la **pérdida esperada posterior** (*posterior expected loss*) de la acción $a$ es $\rho(a\mid y)=\int\mathcal L(\theta,a)\,\pi(\theta\mid y)\,d\theta$. Un **estimador de Bayes** $\delta^\pi$ es uno que minimiza $r(\pi,\delta)$.

Con la **pérdida cuadrática** $\mathcal L(\theta,a)=(a-\theta)^2$, el riesgo es el **error cuadrático medio** (*mean squared error*, ECM) de Inferencia estadística, que se descompone en varianza más sesgo al cuadrado.

**Ejemplo 4.3** (la proporción contra la media posterior con 20 celdas). Con $n=20$ celdas e $y$ defectuosas, compara la proporción $\delta_1=y/20$ con la media posterior de la previa $\text{Beta}(2,2)$, $\delta_2=(y+2)/24$. La primera es insesgada: $R(p,\delta_1)=p(1-p)/20$. La segunda tiene varianza $20p(1-p)/24^2$ y sesgo $(20p+2)/24-p=(2-4p)/24$, así que

$$
R(p,\delta_2)=\frac{20p(1-p)+(2-4p)^2}{576}.
$$

En $p=0{,}05$ los riesgos son 0,00237 y 0,00727: la proporción gana por mucho. En $p=0{,}5$ son 0,0125 y 0,00868: gana la media posterior. Las curvas se cruzan en $p=0{,}20$ y $p=0{,}80$. **Ningún estimador gana para todo $p$**, y el riesgo frecuentista no basta para elegir. El riesgo de Bayes sí da un número por estimador: con la previa uniforme, $r=0{,}008333$ para la proporción y $0{,}008102$ para $\delta_2$; con la $\text{Beta}(2,2)$, $0{,}0100$ y $0{,}008333$.

*Diagrama: **Riesgo cuadrático con n = 20.** La proporción $y/20$ (azul), cero en los extremos y 0,0125 en el centro, y la media posterior $(y+2)/24$ (verde), casi plana; se cruzan en 0,20 y 0,80. Con línea discontinua, el estimador minimax de riesgo constante 0,00835. Los puntos son las mil repeticiones simuladas de la práctica.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#04-diagrama-4))

La pregunta bayesiana se hace **después** de ver los datos: con la posterior en la mano, ¿qué acción minimiza la pérdida que espero? El siguiente teorema dice que esa pregunta, hecha dato por dato, resuelve también la de antes de ver los datos.

**Teorema 4.4** (el estimador de Bayes se calcula dato por dato). Si para cada $y$ la acción $\delta^\pi(y)$ minimiza la pérdida esperada posterior $\rho(a\mid y)$, y $r(\pi,\delta^\pi)<\infty$, entonces $\delta^\pi$ minimiza el riesgo de Bayes: $r(\pi,\delta^\pi)\le r(\pi,\delta)$ para todo estimador $\delta$.

**Demostración · [Teorema 4.4](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#bay04-fubini).** La idea es intercambiar el orden de las dos integrales. Como la pérdida es no negativa, el teorema de Tonelli permite escribir, con $p(y\mid\theta)\pi(\theta)=\pi(\theta\mid y)\,m(y)$,

$$
r(\pi,\delta)=\int\!\!\int\mathcal L(\theta,\delta(y))\,p(y\mid\theta)\,\pi(\theta)\,dy\,d\theta=\int\Bigl[\int\mathcal L(\theta,\delta(y))\,\pi(\theta\mid y)\,d\theta\Bigr]m(y)\,dy=\int\rho(\delta(y)\mid y)\,m(y)\,dy .
$$

Para cada $y$, $\rho(\delta^\pi(y)\mid y)\le\rho(\delta(y)\mid y)$; integrando contra $m(y)\ge0$, $r(\pi,\delta^\pi)\le r(\pi,\delta)$. $\blacksquare$

∎

*Diagrama: **Dos maneras de llegar al riesgo de Bayes.** Una tabla de $\theta$ por $y$ con la pérdida pesada por la probabilidad conjunta. Promediando cada fila sobre $y$ sale $R(\theta,\delta)$, y luego con la previa, $r(\pi,\delta)$; promediando cada columna con la posterior sale $\rho(y)$, y luego con la marginal $m(y)$, el mismo $r(\pi,\delta)$.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#04-diagrama-5))

*Diagrama: **Flujo de la decisión bayesiana.** Previa y datos dan la posterior; con la pérdida se calcula la pérdida esperada posterior y se minimiza: sale el estimador de Bayes, que es la media, la mediana, un cuantil o la moda según la pérdida. Antes de ver los datos, el riesgo frecuentista promedia sobre $y$ con $\theta$ fijo y el riesgo de Bayes promedia además sobre $\theta$.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#04-diagrama-1))

### Práctica (en la terminal): El error cuadrático medio de dos estimadores, por simulación

Vas a simular mil experimentos de 20 celdas para varios valores de la tasa verdadera y comparar el error cuadrático medio de la proporción y de la media posterior con previa $\text{Beta}(2,2)$, con las fórmulas exactas al lado. Trabaja en la carpeta `estadistica-bayesiana` del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html), con el entorno activado:

```
# Windows
cd $HOME\estadistica-bayesiana
.venv\Scripts\activate

# macOS y Linux
cd ~/estadistica-bayesiana
source .venv/bin/activate
```

1. Guarda este programa como `ecm_binomial.py` en la carpeta.

```
"""Error cuadrático medio de la proporción y de la media posterior con previa Beta(2, 2).

Uso: python ecm_binomial.py   (en la carpeta estadistica-bayesiana)
"""
import numpy as np
import matplotlib.pyplot as plt

rng = np.random.default_rng(2026)
n, reps = 20, 1000
ps = [0.05, 0.1, 0.2, 0.3, 0.5]

print("   p   ECM prop (sim)  ECM Beta(2,2) (sim)  | exacto prop  exacto Beta(2,2)")
sim1, sim2 = [], []
for p in ps:
    y = rng.binomial(n, p, reps)          # mil experimentos de 20 celdas
    prop = y / n                          # proporción muestral (el EMV)
    post = (y + 2) / (n + 4)              # media posterior con Beta(2, 2): (y + a)/(n + a + b)
    e1, e2 = np.mean((prop - p) ** 2), np.mean((post - p) ** 2)
    sim1.append(e1); sim2.append(e2)
    r1 = p * (1 - p) / n
    r2 = (n * p * (1 - p) + (2 - 4 * p) ** 2) / (n + 4) ** 2   # varianza + sesgo²
    print(f"{p:5.2f}   {e1:.5f}         {e2:.5f}              | {r1:.5f}      {r2:.5f}")

# Dónde se cruzan los riesgos exactos
g = np.linspace(0.001, 0.999, 9999)
r1 = g * (1 - g) / n
r2 = (n * g * (1 - g) + (2 - 4 * g) ** 2) / (n + 4) ** 2
cruce = g[np.where(np.diff(np.sign(r1 - r2)))[0]]
print("Los riesgos exactos se cruzan en p =", np.round(cruce, 3))

plt.plot(g, r1, label="proporción y/20")
plt.plot(g, r2, label="media posterior (y+2)/24")
plt.plot(ps, sim1, "o", color="C0")
plt.plot(ps, sim2, "o", color="C1")
plt.xlabel("p verdadera")
plt.ylabel("error cuadrático medio")
plt.legend()
plt.title("Cada estimador gana en una parte del rango")
plt.savefig("ecm_binomial.png", dpi=120)
plt.show()
```

2. Ejecútalo:

```
python ecm_binomial.py
```

**Qué observar:** la tabla simulada da, para $p=0{,}05;\ 0{,}1;\ 0{,}2;\ 0{,}3;\ 0{,}5$, ECM de la proporción 0,00248; 0,00460; 0,00805; 0,01001; 0,01166 y de la media posterior 0,00779; 0,00750; 0,00800; 0,00810; 0,00810. La proporción gana cerca de los extremos y la media posterior en el centro, con el cruce exacto en $p=0{,}202$ y $0{,}798$. En $p=0{,}2$, justo en el cruce, la simulación da ganadora por poco a la media posterior y la fórmula a la proporción: con mil repeticiones, una diferencia de 0,00006 está dentro del error de Monte Carlo. El programa tarda menos de un segundo.

## Teorema: la media posterior minimiza la pérdida cuadrática; la mediana, la absoluta; la moda, la 0-1 (demostración)

Por [Teorema 4.4](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#bay04-fubini), basta minimizar $\rho(a\mid y)$ para cada $y$. Sea $F$ la función de distribución posterior de $\theta$ y supón $E(|\theta|\mid y)<\infty$.

**Definición 4.5** (pérdida lineal asimétrica). Con costos $k_u,k_o>0$, la **pérdida lineal asimétrica** (*asymmetric linear loss*, o *pinball loss* en pronóstico) cobra $k_u$ por unidad de **subestimación** y $k_o$ por unidad de **sobrestimación**:

$$
\mathcal L(\theta,a)=\begin{cases}k_u(\theta-a)&\text{si }a<\theta,\\ k_o(a-\theta)&\text{si }a\ge\theta.\end{cases}
$$

Con $k_u=k_o=1$ es la **pérdida absoluta** $|a-\theta|$.

**Teorema 4.6** (el estimador óptimo según la pérdida). 1. Con pérdida cuadrática, el estimador de Bayes es la **media posterior** $E(\theta\mid y)$.
2. Con pérdida lineal asimétrica, es cualquier **cuantil** $k_u/(k_u+k_o)$ de la posterior; con la absoluta, la **mediana**.
3. Con la pérdida 0-1 $\mathcal L_\varepsilon(\theta,a)=\mathbf 1\{|\theta-a|>\varepsilon\}$, si la densidad posterior es continua y estrictamente unimodal con moda $\theta^\ast$, el estimador de Bayes $a_\varepsilon$ cumple $|a_\varepsilon-\theta^\ast|\le\varepsilon$, y tiende a la **moda** cuando $\varepsilon\to0$.

**Demostración · [Teorema 4.6](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#bay04-estimadores).** **1.** Sumando y restando $\mu=E(\theta\mid y)$, $\rho(a)=E[(\theta-\mu+\mu-a)^2\mid y]=\operatorname{Var}(\theta\mid y)+(\mu-a)^2$, porque el término cruzado $2(\mu-a)E(\theta-\mu\mid y)$ vale cero. Se minimiza en $a=\mu$, y el mínimo es la varianza posterior.

**2.** Por Fubini, $E[(a-\theta)_+]=E\int_{-\infty}^a\mathbf 1\{\theta\le t\}\,dt=\int_{-\infty}^aF(t)\,dt$ y, del mismo modo, $E[(\theta-a)_+]=\int_a^\infty(1-F(t))\,dt$. Entonces

$$
\rho(a)=k_o\int_{-\infty}^aF(t)\,dt+k_u\int_a^\infty\bigl(1-F(t)\bigr)\,dt ,
$$

cuyas derivadas laterales son $k_oF(a^\pm)-k_u(1-F(a^\pm))=(k_o+k_u)F(a^\pm)-k_u$. Como $F$ es creciente, $\rho$ es convexa: decrece mientras $F(a)<k_u/(k_u+k_o)$ y crece cuando $F(a)>k_u/(k_u+k_o)$. Su mínimo está en los $a$ con $F(a^-)\le q\le F(a)$, $q=k_u/(k_u+k_o)$: los cuantiles $q$. Con $k_u=k_o$, $q=\frac12$.

**3.** $\rho(a)=1-\Pi(a-\varepsilon\le\theta\le a+\varepsilon\mid y)$: hay que encontrar la ventana de ancho $2\varepsilon$ con más probabilidad. La masa de la ventana, $M(a)=F(a+\varepsilon)-F(a-\varepsilon)$, tiene derivada $\pi(a+\varepsilon\mid y)-\pi(a-\varepsilon\mid y)$, así que en el máximo las densidades de los dos extremos son iguales. Si los dos extremos estuvieran del mismo lado de la moda, la densidad sería estrictamente monótona entre ellos y no podrían ser iguales. Entonces $\theta^\ast\in[a_\varepsilon-\varepsilon,a_\varepsilon+\varepsilon]$, es decir, $|a_\varepsilon-\theta^\ast|\le\varepsilon$. $\blacksquare$

∎

**Ejemplo 4.7** (la tasa para la reserva de garantías). Con la posterior $\text{Beta}(15,385)$ y $k_u=4$, $k_o=1$, el estimador de Bayes es el cuantil $4/5=0{,}8$:

$$
\delta^\pi(y)=F^{-1}(0{,}8)=0{,}0452 .
$$

Las otras respuestas: media 0,0375, mediana 0,0367 y moda $(15-1)/(400-2)=0{,}0352$. La posterior es algo asimétrica a la derecha, por eso moda < mediana < media. Con la pérdida asimétrica de finanzas, la pérdida esperada es 0,0141 (en unidades de tasa por costo de sobrestimar) con el cuantil, 0,0188 con la media, 0,0199 con la mediana y 0,0225 con la moda: reportar la media le costaría a la fábrica un tercio más, en promedio. Reportar 0,0452 no es «inflar» la tasa: es decir que, con lo que se sabe, la tasa verdadera queda por debajo de ese valor con probabilidad 0,8, el punto donde un error de cada lado cuesta lo mismo en promedio.

*Diagrama: **Cuatro funciones de pérdida** contra el error $a-\theta$: la cuadrática (parábola), la absoluta (una V), la lineal asimétrica 4 : 1 (una V torcida que castiga más subestimar) y la 0-1 con ventana $2\varepsilon$.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#04-diagrama-2))

*Diagrama: **La posterior de la fábrica y sus cuatro estimadores.** La Beta(15, 385) con la moda 0,0352, la mediana 0,0367, la media 0,0375 y el cuantil 0,8, 0,0452, que deja el área sombreada de 0,8 a su izquierda.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#04-diagrama-3))

> **Laboratorio interactivo: Elige una pérdida (cuadrática, absoluta, asimétrica) y mira dónde cae el estimador óptimo sobre una posterior sesgada**
>
> Elige la posterior (la de la fábrica, la del lote 1 o una muy sesgada) y la pérdida; con la asimétrica, mueve cuánto más cuesta subestimar, y con la 0-1, el ancho de la ventana. La gráfica de arriba dibuja la posterior con el óptimo, la media, la mediana y la moda; la de abajo, la pérdida esperada $\rho(a)$ calculada en una malla fina, con su mínimo. La lectura compara el óptimo con el cuantil $k/(k+1)$ y da la pérdida esperada de los otros estimadores.
>
> El laboratorio calcula ρ(a) = E[L(θ, a) | y] integrando en una malla fina y busca su mínimo. Con la asimétrica, compara el óptimo con el cuantil k/(k+1); con la 0-1, achica ε y mira el óptimo acercarse a la moda.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#04-lab-1

> **Laboratorio interactivo: Juego de predicción: sobre una posterior bimodal, adivina dónde caen la media, la mediana y la moda antes de mostrarlas**
>
> El lote viene de uno de dos proveedores, uno con tasa baja y otro con tasa alta, y la posterior de su tasa es una mezcla de dos betas con semilla. Mueve tus tres apuestas y pulsa «Comprobar»: aparecen los valores verdaderos, tus errores y cuánto vale la densidad en la media comparada con el pico. «Otra posterior» sortea otra mezcla.
>
> El lote viene de uno de dos proveedores de celdas, uno con tasa baja y otro con tasa alta, y no se sabe de cuál: la posterior de su tasa tiene dos jorobas. Mueve tus tres apuestas (triángulos) y pulsa «Comprobar».
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#04-lab-3

## El estimador MAP y su relación con la máxima verosimilitud penalizada

La pérdida 0-1 lleva a la moda, que tiene nombre propio y una lectura que conecta con la estadística clásica.

**Definición 4.8** (estimador de máximo a posteriori). El **estimador MAP** (*maximum a posteriori*, máximo a posteriori) es la moda de la posterior:

$$
\hat\theta_{\text{MAP}}=\arg\max_\theta\ \pi(\theta\mid y)=\arg\max_\theta\ \bigl[\log p(y\mid\theta)+\log\pi(\theta)\bigr].\tag{4.1}
$$

La constante $m(y)$ no depende de $\theta$ y desaparece. La forma de la derecha dice lo esencial: el MAP es el **estimador de máxima verosimilitud penalizada** (*penalized maximum likelihood*) con penalización $-\log\pi(\theta)$. Con una previa plana es el estimador de máxima verosimilitud. Por [Teorema 4.6](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#bay04-estimadores) es el límite de los estimadores de Bayes con pérdida 0-1, aunque en general no es el estimador de Bayes de ninguna pérdida fija.

**Proposición 4.9** (el MAP de una media normal es mínimos cuadrados penalizados). Si $y_1,\dots,y_n\sim N(\mu,\sigma^2)$ con $\sigma$ conocida y $\mu\sim N(\mu_0,\tau^2)$, entonces

$$
\hat\mu_{\text{MAP}}=\arg\min_\mu\Bigl[\sum_{i=1}^n(y_i-\mu)^2+\lambda(\mu-\mu_0)^2\Bigr]=\frac{n\bar y+\lambda\mu_0}{n+\lambda},\qquad\lambda=\frac{\sigma^2}{\tau^2}.\tag{4.2}
$$

**Demostración · [Proposición 4.9](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#bay04-map-normal).** Salvo constantes, $\log p(y\mid\mu)+\log\pi(\mu)=-\frac{1}{2\sigma^2}\sum(y_i-\mu)^2-\frac{1}{2\tau^2}(\mu-\mu_0)^2$. Multiplicar por $-2\sigma^2<0$ cambia el máximo por un mínimo y deja $\sum(y_i-\mu)^2+\frac{\sigma^2}{\tau^2}(\mu-\mu_0)^2$. La derivada, $-2\sum(y_i-\mu)+2\lambda(\mu-\mu_0)=-2n(\bar y-\mu)+2\lambda(\mu-\mu_0)$, se anula en $\mu=(n\bar y+\lambda\mu_0)/(n+\lambda)$, y la segunda derivada, $2(n+\lambda)$, es positiva. $\blacksquare$

∎

**Ejemplo 4.10** (la autonomía media, penalizada hacia 12 horas). Las 20 baterías tienen $\bar y=11{,}645$ h. Con $\sigma=0{,}9$ y la previa $N(12;\,0{,}3^2)$ del [cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html), $\lambda=0{,}81/0{,}09=9$ y

$$
\hat\mu_{\text{MAP}}=\frac{20\cdot11{,}645+9\cdot12}{29}=11{,}7552,
$$

la media posterior del [cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html) (en la normal, media, mediana y moda coinciden). La previa vale como 9 baterías extra que midieron exactamente 12 h. Con $\tau=1$, $\lambda=0{,}81$ y el MAP es 11,6588; con $\tau=0{,}1$, $\lambda=81$ y el MAP es 11,9297.

Con una previa $\text{Beta}(a,b)$, el MAP de una proporción es $(y+a-1)/(n+a+b-2)$: con la de la fábrica, $14/398=0{,}0352$, frente a la máxima verosimilitud $12/300=0{,}04$. En regresión, la misma idea da *ridge* (previa normal sobre los coeficientes, penalización cuadrática) y *lasso* (previa de Laplace, penalización con valor absoluto), que se desarrollan en el [cap. 9](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html); su versión clásica está en [Modelos lineales](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html) y en [Aprendizaje estadístico](https://aaramirez.github.io/aprendizaje-estadistico/02-regresion-y-regularizacion.html).

**Observación 4.11** (el MAP depende de la escala). La moda de una densidad no sobrevive a un cambio de variable, porque el factor $|g'(\varphi)|$ de la regla del cambio de variable del [cap. 3](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html) mueve el pico. Para $\text{Beta}(a,b)$ y $\varphi=\operatorname{logit}p$, la densidad de $\varphi$ es proporcional a $p^a(1-p)^b$, con pico en $p=a/(a+b)$. Con $\text{Beta}(15,385)$, la moda en la escala de $p$ es 0,0352, y la moda en la escala logit, devuelta a $p$, es $15/400=0{,}0375$. La mediana y los demás cuantiles sí se transforman bien con funciones crecientes. En alta dimensión, además, la moda puede ser un punto atípico: casi toda la probabilidad de una normal en 100 dimensiones está lejos de su pico.

*Diagrama: **El MAP de la autonomía como mínimos cuadrados penalizados.** El MAP contra el peso $\lambda=\sigma^2/\tau^2$ en escala logarítmica: sube de 11,645 h (la media de los datos) a 12 h (la media previa), y pasa por 11,7552 en $\lambda=9$.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#04-diagrama-6))

*Diagrama: **El MAP depende de la escala.** La Beta(15, 385) en la escala de $p$, con moda 0,0352, y en la escala logit, con moda en $-3{,}245$, que devuelta a $p$ da 0,0375.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#04-diagrama-7))

> **Laboratorio interactivo: MAP como mínimos cuadrados penalizados: mueve la varianza de la previa normal y mira el MAP seguir al estimador penalizado con el λ que le corresponde**
>
> Mueve la desviación $\tau$ de la previa (en escala logarítmica) y la desviación $\sigma$ de una batería. Arriba, las dos partes del criterio, $\sum(y_i-\mu)^2$ y $\lambda(\mu-12)^2$, su suma y, punteada encima, $-2\sigma^2\log\pi(\mu\mid y)$ más una constante, que coincide con la suma. Abajo, el camino del MAP cuando $\lambda$ va de 0,01 a 1000. La lectura da $\lambda$, la cuenta de [(4.2)](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#eq:bay04-map-normal) y el peso de la previa. El botón carga la previa del cap. 2.
>
> Datos: las 20 baterías de autonomía (media 11,645 h). Previa N(12, τ²) para la media μ, con σ conocida. El MAP minimiza Σ(yᵢ − μ)² + λ(μ − 12)² con λ = σ²/τ²: una previa normal es una penalización cuadrática hacia 12.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#04-lab-4

## Admisibilidad de los estimadores de Bayes

Que ningún estimador gane para todo $\theta$ no impide descartar algunos: los que pierden en todas partes.

**Definición 4.12** (admisibilidad). Un estimador $\delta'$ **domina** a $\delta$ si $R(\theta,\delta')\le R(\theta,\delta)$ para todo $\theta$, con desigualdad estricta para algún $\theta$. Un estimador es **inadmisible** si algún otro lo domina, y **admisible** (*admissible*) si ninguno lo domina.

**Teorema 4.13** (los estimadores de Bayes son admisibles). Si $\delta^\pi$ es el único estimador de Bayes para la previa $\pi$ (cualquier otro estimador de Bayes coincide con él con probabilidad 1 bajo cada $\theta$) y $r(\pi,\delta^\pi)<\infty$, entonces $\delta^\pi$ es admisible.

**Demostración · [Teorema 4.13](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#bay04-bayes-admisible).** Supón que $\delta'$ domina a $\delta^\pi$. Integrando $R(\theta,\delta')\le R(\theta,\delta^\pi)$ contra $\pi$, $r(\pi,\delta')\le r(\pi,\delta^\pi)<\infty$. Como $\delta^\pi$ minimiza el riesgo de Bayes, también $r(\pi,\delta^\pi)\le r(\pi,\delta')$, así que son iguales y $\delta'$ es otro estimador de Bayes. Por la unicidad, $\delta'=\delta^\pi$ con probabilidad 1 bajo cada $\theta$, y entonces $R(\theta,\delta')=R(\theta,\delta^\pi)$ para todo $\theta$, en contra de la desigualdad estricta de la dominación. $\blacksquare$

∎

Con pérdida cuadrática y una previa propia con varianza finita, la media posterior es el único estimador de Bayes, así que **toda media posterior de una previa propia es admisible**: la $(y+2)/24$ del ejemplo lo es. Admisible no quiere decir bueno: el estimador constante $\delta\equiv0{,}03$, que ignora los datos, es el estimador de Bayes de una previa que pone toda la masa en 0,03, tiene riesgo 0 en $p=0{,}03$ y nadie le gana allí: es admisible, y pésimo casi siempre. En cambio, la proporción de solo las primeras 10 de las 20 celdas tiene riesgo $p(1-p)/10$, el doble que la de las 20 en todo $p$: está dominada. El **teorema de la clase completa** de Wald dice, bajo condiciones de regularidad, que todo estimador admisible es de Bayes o límite de estimadores de Bayes; la proporción $y/n$, por ejemplo, es admisible y es el límite de las medias posteriores con $\text{Beta}(\varepsilon,\varepsilon)$.

**Corolario 4.14** (un estimador de Bayes de riesgo constante es minimax). Si $\delta^\pi$ es de Bayes para $\pi$ y su riesgo $R(\theta,\delta^\pi)=c$ es constante, entonces minimiza el riesgo máximo: $\sup_\theta R(\theta,\delta)\ge c$ para todo $\delta$.

**Demostración · [Corolario 4.14](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#bay04-minimax).** Si hubiera $\delta$ con $\sup_\theta R(\theta,\delta)<c$, entonces $r(\pi,\delta)<c=r(\pi,\delta^\pi)$, y $\delta^\pi$ no sería de Bayes. $\blacksquare$

∎

Para la binomial, la previa $\text{Beta}(\sqrt n/2,\sqrt n/2)$ da el estimador $(y+\sqrt n/2)/(n+\sqrt n)$, de riesgo constante $n/(4(n+\sqrt n)^2)$: con $n=20$, la previa es $\text{Beta}(2{,}236;\,2{,}236)$ y el riesgo, 0,00835. La $\text{Beta}(2,2)$ de la práctica está muy cerca de ella.

*Diagrama: **Admisibilidad con tres estimadores, n = 20.** La proporción de las 20 celdas (azul); la de solo 10 (naranja discontinuo), con el doble de riesgo en todo $p$: dominada. Y la constante 0,03 (morada), con riesgo cero en $p=0{,}03$: admisible, aunque sea mala casi siempre.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#04-diagrama-8))

## El efecto de Stein y la contracción hacia una media común

Si cada planta estima su tasa con sus propias celdas, ¿puede ayudar mirar las otras plantas? Charles Stein (1956) dio una respuesta que pareció un error.

**Teorema 4.15** (James-Stein). Sea $X\sim N_k(\theta,I)$, con $k\ge3$ y pérdida $\|\delta-\theta\|^2$. El estimador de James y Stein (1961)

$$
\delta^{JS}(X)=\Bigl(1-\frac{k-2}{\|X\|^2}\Bigr)X\tag{4.3}
$$

tiene riesgo $R(\theta,\delta^{JS})=k-(k-2)^2\,E_\theta\bigl[1/\|X\|^2\bigr]<k=R(\theta,X)$ para todo $\theta$: domina al estimador de máxima verosimilitud $X$, que es inadmisible.

**Demostración · [Teorema 4.15](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#bay04-james-stein).** Se usa el **lema de Stein**: si $Z\sim N(\theta,1)$ y $h$ es derivable con $E|h'(Z)|<\infty$, entonces $E[(Z-\theta)h(Z)]=E[h'(Z)]$, que sale integrando por partes con $\phi'(z-\theta)=-(z-\theta)\phi(z-\theta)$. Escribe $\delta^{JS}=X-g(X)$ con $g(x)=(k-2)x/\|x\|^2$. Entonces

$$
E\|\delta^{JS}-\theta\|^2=E\|X-\theta\|^2-2\sum_iE[(X_i-\theta_i)g_i(X)]+E\|g(X)\|^2 .
$$

El primer término es $k$. Por el lema, coordenada a coordenada, $E[(X_i-\theta_i)g_i(X)]=E[\partial_ig_i(X)]$, y $\sum_i\partial_i\frac{x_i}{\|x\|^2}=\sum_i\bigl(\frac{1}{\|x\|^2}-\frac{2x_i^2}{\|x\|^4}\bigr)=\frac{k-2}{\|x\|^2}$, así que el término del medio es $-2(k-2)^2E[1/\|X\|^2]$. El último es $(k-2)^2E[1/\|X\|^2]$. Sumando queda $k-(k-2)^2E[1/\|X\|^2]$. La esperanza es finita porque $k\ge3$: cerca del origen, $1/\|x\|^2$ es integrable en dimensión 3 o más. $\blacksquare$

∎

La lectura bayesiana quita el misterio. Si $\theta_i\sim N(\mu,\tau^2)$, la media posterior de cada $\theta_i$ es $\mu+(1-B)(X_i-\mu)$ con $B=1/(1+\tau^2)$: se **contrae** hacia la media común, más cuanto más se parecen los $\theta_i$. James-Stein estima $B$ con los propios datos; hacia la media común $\bar X$, con $k\ge4$, la versión es $\bar X+\bigl(1-\frac{k-3}{S}\bigr)_+(X-\bar X)$, con $S=\sum(X_i-\bar X)^2$ y la parte positiva $(\cdot)_+$ para no pasarse del centro. Es **Bayes empírico**: la previa se estima con los datos, como en el [cap. 11](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html).

**Ejemplo 4.16** (las veinte plantas, contraídas). Supón que cada una de las veinte plantas prueba 100 celdas, con sus tasas verdaderas de `celdas.py` (que solo se conocen en la simulación). Con NumPy y semilla 2026, en la primera muestra la media de las proporciones es 0,0475, la varianza de cada una se estima con $\bar X(1-\bar X)/100$ y el factor de contracción sale 0,299: cada proporción se acerca un 70 % a la media. El error cuadrático total baja de 0,00576 a 0,00475. En mil repeticiones, de 0,00836 a 0,00486: **42 % menos**. Pero el total no es cada uno: la planta 13, la problemática, con tasa verdadera 0,0940 y proporción 0,10 en esa muestra, queda contraída a 0,0632, mucho peor que su proporción. La contracción ayuda al conjunto y perjudica a la planta que es distinta de verdad; el modelo jerárquico del [cap. 11](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html) deja que los datos decidan cuánto contraer.

*Diagrama: **Contracción de James-Stein con las veinte plantas.** Por cada planta, la proporción cruda de 100 celdas (azul), la flecha hasta la estimación contraída (verde) hacia la media común 0,0475 y la tasa verdadera (raya negra). El error total baja 42 % en promedio, pero la planta 13 queda lejos de su tasa real.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#04-diagrama-9))

> **Laboratorio interactivo: Contracción de James-Stein: varias medias a la vez, y el error total de estimarlas por separado frente a contraerlas**
>
> Elige el problema (k medias normales o las veinte plantas con 100 celdas cada una) y hacia dónde contraer (la media común o el cero). Mueve $k$, la dispersión $\tau$ de las medias verdaderas y su centro. Arriba, una repetición con los valores verdaderos, las estimaciones por separado y las contraídas; abajo, el error total promedio de cada una mientras se acumulan repeticiones con «Repetir 2000 veces». Contrae hacia el cero con el centro en 6: ¿cuánto se gana?
>
> James-Stein hacia la media común: X̄ + (1 − (k − 3)σ²/S)₊ (X − X̄), con S = Σ(Xᵢ − X̄)². Hacia el cero: (1 − (k − 2)σ²/‖X‖²)₊ X. Con las plantas, σ² se estima con la proporción promedio. Las medias verdaderas se sortean una vez por semilla; las repeticiones cambian solo el ruido.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#04-lab-2

## Propiedades asintóticas: consistencia de la posterior

Todo lo anterior supone un $n$ dado. Queda la pregunta de fondo: con datos sin fin, ¿la posterior encuentra el valor verdadero?

**Definición 4.17** (consistencia de la posterior). Con $y_1,y_2,\dots$ independientes de $p(\cdot\mid\theta_0)$, la posterior es **consistente** en $\theta_0$ (*posterior consistency*) si para todo entorno $U$ de $\theta_0$, $\Pi(\theta\in U\mid y_1,\dots,y_n)\to1$ con probabilidad 1 cuando $n\to\infty$.

**Proposición 4.18** (consistencia en el modelo beta-binomial). Con previa $\text{Beta}(a,b)$ y celdas defectuosas con probabilidad $p_0\in(0,1)$, la posterior de $p$ es consistente en $p_0$.

**Demostración · [Proposición 4.18](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#bay04-consistencia-beta).** Con $y_n$ defectuosas en $n$ celdas, la posterior es $\text{Beta}(a+y_n,\,b+n-y_n)$, de media $m_n=\frac{a+y_n}{a+b+n}$ y varianza $v_n=\frac{m_n(1-m_n)}{a+b+n+1}\le\frac{1}{4(a+b+n+1)}$. Por la ley fuerte de los grandes números ([Probabilidades avanzadas](https://aaramirez.github.io/mate-probabilidades-avanzadas/07-leyes-de-los-grandes-numeros.html)), $y_n/n\to p_0$ con probabilidad 1, y entonces $m_n\to p_0$. Fijo $\varepsilon>0$, para $n$ grande $|m_n-p_0|<\varepsilon/2$, y por la desigualdad de Chebyshev aplicada a la posterior,

$$
\Pi\bigl(|p-p_0|>\varepsilon\mid y\bigr)\le\Pi\bigl(|p-m_n|>\varepsilon/2\mid y\bigr)\le\frac{4v_n}{\varepsilon^2}\le\frac{1}{\varepsilon^2(a+b+n+1)}\to0 .\ \blacksquare
$$

∎

El caso general tiene dos teoremas clásicos, que se enuncian sin demostración. **Doob (1949)**: si el modelo es identificable, la posterior es consistente para casi todo $\theta_0$ según la previa; el «casi todo» puede dejar fuera valores importantes. **Schwartz (1965)**: hay consistencia en $\theta_0$ si la previa da probabilidad positiva a todo entorno de $\theta_0$ en el sentido de la divergencia de Kullback-Leibler, y existen pruebas que separen $\theta_0$ de los valores lejanos. La condición sobre la previa no es un tecnicismo: es la **regla de Cromwell** (*Cromwell's rule*), que pide no dar probabilidad cero a nada que no sea imposible, porque **donde la previa vale cero, la posterior vale cero para siempre**. Si el modelo está mal especificado, la posterior se concentra en el valor del modelo más cercano a la verdad en divergencia de Kullback-Leibler (Berk, 1966). La forma de la posterior concentrada, normal y sin memoria de la previa, es el teorema de Bernstein-von Mises del [cap. 5](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html).

**Ejemplo 4.19** (la posterior se encuentra con 0,04). Con $p_0=0{,}04$, previa $\text{Beta}(3,97)$ y celdas simuladas con NumPy y semilla 2026, la posterior después de 50, 300, 1000 y 5000 celdas tiene medias 0,0267, 0,0350, 0,0327 y 0,0365, y desviaciones típicas 0,0131, 0,0092, 0,0054 y 0,0026. Con 5000 celdas (183 defectuosas) el intervalo del 95 % es (0,0315; 0,0418): contiene a 0,04. La media se acerca a 0,04 de manera irregular, porque sigue a los datos, pero la desviación baja como $1/\sqrt n$, sin vueltas.

*Diagrama: **Consistencia de la posterior.** La previa Beta(3, 97) y las posteriores después de 50, 300, 1000 y 5000 celdas simuladas con tasa 0,04: cada una más angosta y más cerca de la línea discontinua de la tasa verdadera.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#04-diagrama-10))

> **Laboratorio interactivo: Consistencia: con una semilla fija, agrega datos y mira la posterior concentrarse en el valor verdadero; cambia la semilla y repite**
>
> Elige la tasa verdadera y agrega celdas de 50 en 50, de 1000 en 1000 o con la animación hasta 10 000. Arriba, la previa y la posterior con la tasa verdadera; abajo, la media posterior y su intervalo del 95 % contra el número de celdas en escala logarítmica. Marca «previa cortada en 0,03» y pon la tasa verdadera en 0,05: ¿llega la posterior?
>
> Cada celda simulada es defectuosa con probabilidad p (semilla de la lectura). Con la previa cortada, la posterior nunca pone probabilidad donde la previa puso cero: si la verdad está ahí, ningún número de datos la alcanza.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#04-lab-5

> **En la práctica.** **Decidir con pérdidas asimétricas.** La pérdida lineal asimétrica es la *pinball loss* del pronóstico de demanda y de inventarios: `mean_pinball_loss` de scikit-learn, la regresión cuantílica de `statsmodels` (`QuantReg`) y la opción `objective="quantile"` de LightGBM entrenan modelos para el cuantil que pide el costo, como el 0,8 de la fábrica. Las pruebas A/B bayesianas de muchos productos digitales detienen el experimento cuando la **pérdida esperada** de elegir la variante que va ganando cae por debajo de un umbral, en lugar de esperar un valor p. En confiabilidad, la reserva de garantías y el inventario de repuestos se fijan con cuantiles de la posterior de la tasa de fallas. Y la contracción de Stein vive en los modelos jerárquicos con que se estiman tasas de muchas plantas, tiendas o regiones a la vez.

## Ejercicios

**Ejercicio 4.1** ★☆☆. Con la posterior $\text{Beta}(15,385)$, ¿qué cuantil es el estimador de Bayes si sobrestimar cuesta el triple que subestimar?

**Pista.** $q=k_u/(k_u+k_o)$ con $k_u=1$, $k_o=3$.

**Solución.** $q=1/4$: el cuantil 0,25 de la posterior. Si pasarse es más caro, conviene quedarse por debajo de la mediana.

**Ejercicio 4.2** ★☆☆. Calcula el MAP y la media posterior de $p$ con previa uniforme y 12 defectuosas en 300.

**Pista.** La posterior es $\text{Beta}(13,289)$.

**Solución.** MAP $=12/300=0{,}04$, la máxima verosimilitud; media $13/302=0{,}0430$.

**Ejercicio 4.3** ★★☆. Calcula el riesgo cuadrático de $\delta_c=(y+c)/(n+2c)$ y comprueba que con $c=\sqrt n/2$ es constante.

**Pista.** Varianza $np(1-p)/(n+2c)^2$, sesgo $c(1-2p)/(n+2c)$.

**Solución.** $R=\frac{np(1-p)+c^2(1-2p)^2}{(n+2c)^2}$. Como $(1-2p)^2=1-4p(1-p)$, el numerador es $c^2+(n-4c^2)p(1-p)$, constante si $c^2=n/4$. Entonces $R=\frac{n/4}{(n+\sqrt n)^2}$: 0,00835 con $n=20$.

**Ejercicio 4.4** ★★☆. Demuestra que el riesgo de Bayes del estimador de Bayes con pérdida cuadrática es la esperanza, según la marginal, de la varianza posterior.

**Pista.** Usa la demostración de [Teorema 4.4](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#bay04-fubini) y el punto 1 de [Teorema 4.6](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#bay04-estimadores).

**Solución.** $r(\pi,\delta^\pi)=\int\rho(\delta^\pi(y)\mid y)\,m(y)\,dy$, y con la media posterior $\rho$ vale $\operatorname{Var}(\theta\mid y)$. Así $r=E_m[\operatorname{Var}(\theta\mid Y)]$.

**Ejercicio 4.5** ★★☆. Con la previa de Laplace $\pi(\mu)\propto e^{-|\mu-12|/b}$ para la autonomía media y $\sigma$ conocida, escribe el criterio que minimiza el MAP. ¿Qué cambia respecto de [(4.2)](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#eq:bay04-map-normal)?

**Pista.** $-2\sigma^2\log\pi(\mu)=\frac{2\sigma^2}{b}|\mu-12|$.

**Solución.** $\sum(y_i-\mu)^2+\lambda|\mu-12|$ con $\lambda=2\sigma^2/b$. La derivada es $-2n(\bar y-\mu)+\lambda\operatorname{signo}(\mu-12)$: si $|\bar y-12|\le\lambda/(2n)$ el MAP es exactamente 12; si no, es $\bar y$ movido $\lambda/(2n)$ hacia 12. Es el umbral suave del *lasso*, que el cap. 9 desarrolla.

**Ejercicio 4.6** ★★☆. Con $k=20$ y $\theta=0$, calcula el riesgo de James-Stein hacia el cero. Usa que $\|X\|^2\sim\chi^2_k$ y $E[1/\chi^2_k]=1/(k-2)$.

**Pista.** Sustituye en el teorema [Teorema 4.15](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#bay04-james-stein).

**Solución.** $R=k-(k-2)^2/(k-2)=k-(k-2)=2$, contra 20 del estimador por separado: diez veces menos. Lejos del origen la ganancia se achica, porque $E[1/\|X\|^2]\to0$.

**Ejercicio 4.7** ★★★. Demuestra que con la pérdida ponderada $\mathcal L(\theta,a)=w(\theta)(a-\theta)^2$, $w>0$, el estimador de Bayes es $E[w(\theta)\theta\mid y]/E[w(\theta)\mid y]$. ¿Qué sale para $p$ con $w(p)=1/(p(1-p))$ y posterior $\text{Beta}(\alpha,\beta)$?

**Pista.** Deriva $\rho(a)=E[w(\theta)(a-\theta)^2\mid y]$ respecto de $a$.

**Solución.** $\rho'(a)=2E[w(\theta)(a-\theta)\mid y]=0$ da $a=E[w\theta\mid y]/E[w\mid y]$. Con $w=1/(p(1-p))$, las dos esperanzas son cocientes de funciones beta y queda $(\alpha-1)/(\alpha+\beta-2)$, la moda: con $\text{Beta}(13,289)$ (previa uniforme), $12/300$, la máxima verosimilitud.

**Ejercicio 4.8** ★★★. Muestra que la proporción $y/n$ no es el estimador de Bayes, con pérdida cuadrática, de ninguna previa propia sobre $(0,1)$ que dé probabilidad positiva a todo intervalo.

**Pista.** Si lo fuera, con $y=0$ la media posterior sería 0.

**Solución.** Con $y=0$, la posterior es proporcional a $(1-p)^n\pi(p)$, que da probabilidad positiva a todo intervalo de $(0,1)$; su media es estrictamente positiva, y no puede ser $0/n=0$. Por eso la admisibilidad de $y/n$ necesita otro argumento (el límite de las $\text{Beta}(\varepsilon,\varepsilon)$, o el método de Blyth).

## Con la IA

### Prompt para la IA: ¿Qué número reporto?

```
Te voy a describir una decisión de mi trabajo que depende de un número incierto (un pronóstico de demanda, una tasa de fallas, un tiempo de entrega) y qué pasa si me quedo corto o me paso. Ayúdame a escribir la pérdida, a estimar el cociente entre los dos costos y a decir qué cuantil de mi distribución debería reportar. Pregúntame lo que falte.
```

### Prompt para la IA: Revisa mi demostración del cuantil

```
Te voy a pasar mi demostración de que el estimador de Bayes con pérdida lineal asimétrica es el cuantil k_u/(k_u + k_o) de la posterior. Revisa cómo escribí la pérdida esperada, la derivada y el argumento de convexidad. Señala el primer error sin darme la demostración completa.
```

## La idea clave

La teoría de la decisión separa lo que se sabe (la posterior) de lo que cuesta equivocarse (la pérdida). Con la pérdida cuadrática el mejor número es la media; con la absoluta, la mediana; con la 0-1, la moda, y con una pérdida asimétrica, un cuantil: la fábrica, que paga cuatro veces más por quedarse corta, debe reportar 0,0452 y no 0,0375. El MAP es máxima verosimilitud penalizada por el logaritmo de la previa, pero depende de la escala. Los estimadores de Bayes son admisibles; el de máxima verosimilitud de tres o más medias no lo es, y contraerlas hacia una media común, como James-Stein, baja el error total aunque pueda perjudicar a la planta distinta. Con datos suficientes la posterior se concentra en la verdad, si la previa no la excluyó. **El estimador bayesiano no es un número, es una decisión: cambia con la pérdida que se quiere evitar.**

## Pruébate

### Pruébate

- **¿Qué diferencia hay entre el riesgo frecuentista y el riesgo de Bayes?**
  Respuesta: El frecuentista es una función de $\theta$ (promedia sobre los datos); el de Bayes es un número (promedia además sobre $\theta$ con la previa).
- **¿Qué estimador minimiza la pérdida absoluta?**
  Respuesta: La mediana posterior.
- **Si subestimar cuesta 4 y sobrestimar 1, ¿qué cuantil se reporta?**
  Respuesta: El cuantil 0,8; con la posterior de la fábrica, 0,0452.
- **¿Qué es el MAP con una previa uniforme?**
  Respuesta: El estimador de máxima verosimilitud.
- **¿Admisible quiere decir bueno?**
  Respuesta: No: el estimador constante 0,03 es admisible y casi siempre es malo; admisible solo quiere decir que ningún otro lo domina.
- **¿Desde qué dimensión es inadmisible el estimador de máxima verosimilitud de una media normal?**
  Respuesta: Desde $k=3$.
- **¿Qué dice la regla de Cromwell?**
  Respuesta: Que no se dé probabilidad previa cero a nada que no sea imposible, porque la posterior nunca la recupera.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué hicieron Efron y Morris con los promedios de bateo de 18 jugadores de béisbol en 1970 y qué mostraron sobre James-Stein?
   Pista: busca «Efron Morris 1975 baseball James-Stein».
2. ¿Qué es el método de Blyth para probar que un estimador es admisible?
   Pista: busca «Blyth's method admissibility».
3. ¿Qué es el problema del vendedor de periódicos (*newsvendor*) y qué cuantil resuelve?
   Pista: busca «newsvendor problem critical fractile».
4. ¿Qué es la función de pérdida LINEX (*linear-exponential*, lineal-exponencial) de Varian y por qué se usa en estimación de costos?
   Pista: busca «LINEX loss function Varian Zellner».
5. ¿Qué mostraron Diaconis y Freedman sobre la inconsistencia de las posteriores en modelos no paramétricos?
   Pista: busca «Diaconis Freedman 1986 consistency of Bayes estimates».

## Para saber más

### Para saber más

- [Bayes estimator](https://en.wikipedia.org/wiki/Bayes_estimator) · estimadores de Bayes, riesgo y pérdidas comunes, en inglés
- [Loss function](https://en.wikipedia.org/wiki/Loss_function) · funciones de pérdida en estadística y en decisión, en inglés
- [Admissible decision rule](https://en.wikipedia.org/wiki/Admissible_decision_rule) · admisibilidad y el teorema de la clase completa, en inglés
- [James–Stein estimator](https://en.wikipedia.org/wiki/James%E2%80%93Stein_estimator) · el estimador, su riesgo y su versión hacia la media, en inglés
- [Maximum a posteriori estimation](https://en.wikipedia.org/wiki/Maximum_a_posteriori_estimation) · el MAP y su relación con la regularización, en inglés
- [mean_pinball_loss en scikit-learn](https://scikit-learn.org/stable/modules/generated/sklearn.metrics.mean_pinball_loss.html) · la pérdida lineal asimétrica en aprendizaje automático, en inglés
- [Cromwell's rule](https://en.wikipedia.org/wiki/Cromwell%27s_rule) · por qué no se da probabilidad cero a lo posible, en inglés
