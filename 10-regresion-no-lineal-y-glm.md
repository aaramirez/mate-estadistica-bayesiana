---
titulo: "Regresión no lineal y modelos lineales generalizados bayesianos"
curso: "Estadística bayesiana"
posicion: "Capítulo 10 de 13"
url: https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
---

# Regresión no lineal y modelos lineales generalizados bayesianos

*La fábrica puso 60 celdas en un banco de 30 a 70 °C y 24 fallaron. La pregunta es a qué temperatura falla la mitad, y la respuesta bayesiana es una distribución: 53,9 °C, entre 51,0 y 56,9. No hay fórmula que la dé. La verosimilitud de una logística, de una Poisson o de una curva en S no se combina con ninguna previa en una familia conocida, y la posterior se obtiene con una malla o con un muestreador. Este capítulo arma esas verosimilitudes, demuestra por qué la de un modelo lineal generalizado con previa normal tiene una sola cima, y muestra lo que el muestreador sufre cuando los parámetros no se distinguen, cuando los datos se separan o cuando la parametrización dibuja una cresta.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html.

El material de Matemática está en proceso de curado: puede tener errores.

El [cap. 8](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html) resolvió la regresión lineal con lápiz: con errores normales y previa conjugada, la posterior es otra normal-gamma inversa. El [cap. 9](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html) cambió la previa y los errores y ya necesitó el muestreo de Gibbs. Aquí la que cambia es la media: la respuesta depende de los parámetros de forma no lineal, o su distribución no es normal. La máxima verosimilitud de estos modelos está en [Modelos lineales, cap. 11](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html); los muestreadores, en el [cap. 7](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html). Este capítulo los junta.

## La función de verosimilitud de un modelo no lineal

> **Imagínalo así.** Con el modelo lineal, la posterior era una ciudad con mapa: se llega por la autopista de una fórmula. Con un modelo no lineal es una sierra con niebla. Se puede medir la altura en cualquier punto en que uno se pare, pero no hay mapa: para conocer la forma de la sierra hay que caminarla. La altura es la verosimilitud por la previa; caminar es lo que hace el muestreador.

**Observación 10.1** (La fábrica). Celdas Ejemplo, la fábrica de celdas de ion de litio del curso, trae dos ensayos nuevos (ficticios, de `celdas.py` con semilla 2026). En el **banco**, 60 celdas se calientan a una temperatura fija entre 30 y 70 °C, de 4 en 4 grados, y se anota si fallan: fallan 24. En la **degradación**, una celda se carga y descarga 1500 veces y cada 100 ciclos se mide cuánta capacidad perdió: de 0 % al principio a unos 24 % al final, con forma de S.

**Definición 10.2** (regresión no lineal). Un **modelo de regresión no lineal** (*nonlinear regression model*) es $y_i=f(x_i;\theta)+\varepsilon_i$ con $\varepsilon_i$ independientes $N(0,\sigma^2)$ y $f$ no lineal en el parámetro $\theta\in\mathbb R^p$. Su verosimilitud es

$$
L(\theta,\sigma;y)=\prod_{i=1}^n\frac{1}{\sigma\sqrt{2\pi}}\exp\Big(-\frac{(y_i-f(x_i;\theta))^2}{2\sigma^2}\Big),\tag{10.1}
$$

y la posterior es $\pi(\theta,\sigma\mid y)\propto\pi(\theta,\sigma)\,L(\theta,\sigma;y)$.

La degradación pide la **curva logística de tres parámetros** (*three-parameter logistic curve*):

$$
f(c;K,m,s)=\frac{K}{1+e^{-(c-m)/s}},\tag{10.2}
$$

donde $c$ son los ciclos, $K$ es el **techo** (la pérdida a la que tiende), $m$ el **punto medio** (el ciclo en que la pérdida llega a $K/2$) y $s$ la **escala** (cuántos ciclos tarda en subir: la pendiente en $m$ es $K/(4s)$). Es lineal en $K$, pero no en $m$ ni en $s$. Por mínimos cuadrados no lineales, los 16 puntos dan $\hat K=24{,}87$ %, $\hat m=794{,}7$ ciclos, $\hat s=177{,}4$ ciclos y $\hat\sigma=0{,}504$.

Un contraejemplo útil: $f(x;a,b)=a\,e^{bx}$ parece no lineal en los dos, pero para cada $b$ fijo es lineal en $a$, así que el mejor $a$ tiene fórmula, $a(b)=\sum y_ie^{bx_i}/\sum e^{2bx_i}$. Lo que no tiene despeje es la ecuación de $b$. Ese es el caso típico: algunos parámetros entran de forma lineal y otros no, y basta uno de los segundos para que no haya fórmula cerrada.

*Diagrama: **La degradación y sus tres parámetros.** Los 16 puntos de capacidad perdida contra los ciclos y la curva [(10.2)](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#eq:bay10-logis3) ajustada. La línea discontinua horizontal es el techo $K=24{,}87$; la vertical, el punto medio $m=795$, donde la curva vale $K/2$; la recta punteada es la tangente en $m$, de pendiente $K/(4s)$, y los puntos $m\pm s$ marcan dónde la curva pasa del 27 % al 73 % del techo.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#10-diagrama-1))

**Definición 10.3** (modelo lineal generalizado). Un **modelo lineal generalizado** (*generalized linear model*, GLM) tiene tres piezas: cada $y_i$ sigue una distribución de la familia exponencial con media $\mu_i$; un **predictor lineal** (*linear predictor*) $\eta_i=x_i^\top\beta$; y una **función de enlace** (*link function*) $g$ con $g(\mu_i)=\eta_i$. El enlace es **canónico** si $\eta_i$ es el parámetro natural, es decir, si la densidad se escribe $p(y_i\mid\eta_i)=h(y_i)\exp\{y_i\eta_i-b(\eta_i)\}$.

La familia exponencial y su parámetro natural están en [Inferencia, cap. 4](https://aaramirez.github.io/mate-inferencia/04-suficiencia-y-familia-exponencial.html). Para la **regresión logística** (*logistic regression*), $y_i\in\{0,1\}$, $\mu_i=p_i$, el enlace canónico es el logit, $\eta_i=\log\frac{p_i}{1-p_i}$, y $b(\eta)=\log(1+e^\eta)$. Para la **regresión de Poisson** (*Poisson regression*), $y_i\in\{0,1,2,\dots\}$, $\mu_i=\lambda_i$, el enlace canónico es el logaritmo y $b(\eta)=e^\eta$. En los dos casos la log-verosimilitud es

$$
\ell(\beta)=\sum_{i=1}^n\big[y_i\,x_i^\top\beta-b(x_i^\top\beta)\big]+\text{cte}.\tag{10.3}
$$

*Diagrama: **Anatomía de un GLM.** Dos filas con las mismas tres cajas: el predictor lineal $\eta=\alpha+\beta x$, que puede valer cualquier real; el enlace inverso, que lo lleva a la escala de la media (la inversa del logit da una probabilidad entre 0 y 1; la exponencial, una tasa positiva); y la distribución de $y$ (Bernoulli o Poisson). La previa va sobre $\alpha$ y $\beta$, en la escala de $\eta$.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#10-diagrama-2))

> **Laboratorio interactivo: Superficie de verosimilitud: mueve los dos parámetros de una curva exponencial y mira el punto recorrer un mapa de calor sin fórmula cerrada para su máximo**
>
> El laboratorio ajusta $y=a\,e^{b\,c/100}$ a los ocho primeros puntos de la degradación (de 0 a 700 ciclos). Mueve $a$ y $b$, o toca el mapa: el punto recorre la suma de cuadrados del error, que con $\sigma$ perfilada es la log-verosimilitud al revés, y abajo se dibuja la curva. La línea punteada es el mejor $a$ para cada $b$, que sí tiene fórmula. «Buscar el máximo» corre Gauss-Newton desde tu punto y dibuja su camino hasta $(0{,}4486;\ 0{,}4337)$, con suma de cuadrados $2{,}4235$. Mira la forma del valle: largo y curvo, porque subir $a$ se compensa bajando $b$.
>
> Datos: la capacidad perdida en los ciclos 0, 100, …, 700 (los ocho primeros de la degradación). Modelo y = a·e^(b·c/100) + error normal. Con σ perfilada, la log-verosimilitud es −(n/2)·log(SCE/n): el mapa de la SCE es el de la verosimilitud al revés. Toca o arrastra el mapa para mover el punto.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#10-lab-3

## Por qué aquí no hay fórmula cerrada y hace falta MCMC

En el modelo lineal normal, la log-verosimilitud es cuadrática en $\beta$ y, con previa normal, la posterior también: completar el cuadrado da su media y su covarianza. En [(10.3)](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#eq:bay10-lglm) el término $b(x_i^\top\beta)$ no es cuadrático, así que la log-posterior tampoco lo es, y su constante de normalización

$$
m(y)=\int_{\mathbb R^p}\exp\Big\{\sum_i\big[y_ix_i^\top\beta-b(x_i^\top\beta)\big]\Big\}\,\pi(\beta)\,d\beta
$$

no se reduce a ninguna integral conocida. Sin $m(y)$ no hay medias, cuantiles ni probabilidades posteriores por fórmula. Lo que sí hay es la log-posterior sin la constante, que se evalúa en cualquier punto; con eso alcanza para una malla o para un muestreador, que solo usan cocientes de la posterior.

Una malla con $k$ puntos por eje cuesta $k^p$ evaluaciones: con $k=200$ son 40 000 para la logística del banco ($p=2$), pero $3{,}2\cdot10^{11}$ para un modelo de cinco parámetros. Por eso la malla queda para una o dos dimensiones, la aproximación de Laplace del [cap. 5](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html) para posteriores casi normales, y el resto es **MCMC** (*Markov chain Monte Carlo*, Monte Carlo por cadenas de Markov) del [cap. 7](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html): hoy, **NUTS** (*No-U-Turn Sampler*, el muestreador hamiltoniano que ajusta solo la longitud de sus trayectorias) en Stan, PyMC o Bambi. La construcción de los algoritmos está en [Simulación](https://aaramirez.github.io/mate-simulacion/temario.html).

Sin fórmula cerrada, ¿al menos sabemos que la posterior tiene una sola cima? En los GLM con enlace canónico y previa normal, sí.

**Teorema 10.4** (la log-posterior de un GLM canónico con previa normal es estrictamente cóncava). En un GLM con enlace canónico, con $b$ dos veces derivable y $b''>0$, y previa $\beta\sim N(m_0,\Sigma_0)$, la log-posterior $\log\pi(\beta\mid y)$ es estrictamente cóncava en $\mathbb R^p$. En consecuencia, tiene a lo sumo un máximo, el **MAP** (*maximum a posteriori*, la moda posterior); si existe, es el único punto crítico, y los conjuntos $\{\beta:\pi(\beta\mid y)\ge c\}$ son convexos.

La idea: la parte de la verosimilitud tiene hessiana semidefinida negativa porque $b''$ es una varianza, y la previa le suma una matriz definida negativa.

**Demostración · [Teorema 10.4](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#bay10-concava).** Por [(10.3)](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#eq:bay10-lglm), $\log\pi(\beta\mid y)=\sum_i[y_ix_i^\top\beta-b(x_i^\top\beta)]-\tfrac12(\beta-m_0)^\top\Sigma_0^{-1}(\beta-m_0)+\text{cte}$. El gradiente es $\sum_i(y_i-b'(x_i^\top\beta))x_i-\Sigma_0^{-1}(\beta-m_0)$ y la hessiana,

$$
H(\beta)=-\sum_{i=1}^nb''(x_i^\top\beta)\,x_ix_i^\top-\Sigma_0^{-1}.
$$

Para $v\ne0$, $v^\top Hv=-\sum_ib''(x_i^\top\beta)(x_i^\top v)^2-v^\top\Sigma_0^{-1}v$. El primer término es $\le0$ porque $b''>0$, y el segundo es $<0$ porque $\Sigma_0^{-1}$ es definida positiva. Así $H(\beta)$ es definida negativa en todo $\beta$ y la función es estrictamente cóncava. Si $\beta_1\ne\beta_2$ fueran dos máximos, en el punto medio la función valdría estrictamente más que en ellos, absurdo. Un punto crítico de una función cóncava y derivable es un máximo global, así que es único. Por último, si $\pi(\beta_1\mid y)\ge c$ y $\pi(\beta_2\mid y)\ge c$, la concavidad del logaritmo de la posterior da $\log\pi(t\beta_1+(1-t)\beta_2\mid y)\ge\log c$. En la logística, $b''(\eta)=p(1-p)$; en la Poisson, $b''(\eta)=e^\eta=\lambda$. $\blacksquare$

∎

El teorema no da la posterior, pero dice que no hay trampas: una sola cima y sin islas. Los muestreadores lo agradecen. La curva de degradación no es un GLM y no tiene esa garantía: allí $K$ y $m$ pueden compensarse, como se ve abajo.

**Ejemplo 10.5** (la logística del banco en una malla). Con $x=(T-50)/10$ (temperatura centrada en 50 °C y en decenas de grado), el modelo es $\operatorname{logit}p_i=\alpha+\beta x_i$, con previas $\alpha,\beta\sim N(0;\,2{,}5^2)$ independientes. En una malla de $601\times751$ puntos, la posterior da $E(\alpha\mid y)=-1{,}300$, 95 % $(-2{,}51;\,-0{,}27)$, y $E(\beta\mid y)=3{,}367$, 95 % $(1{,}97;\,5{,}20)$, con correlación $-0{,}52$. La máxima verosimilitud era $(-1{,}401;\,3{,}496)$: la previa acerca un poco los coeficientes a cero. La **temperatura del 50 %**, $T_{50}=50-10\alpha/\beta$, es una función de los dos parámetros, y su posterior sale de la misma malla: media 53,88 °C, 95 % (50,95; 56,86). Por cada 10 °C, los momios de falla se multiplican por $e^{\beta}$, que vale $e^{3{,}37}\approx29$ en la media posterior.

*Diagrama: **Del modelo a la posterior sin fórmula cerrada.** Se escribe la log-posterior sin la constante; si hay uno o dos parámetros, una malla fina; si hay más, MCMC (NUTS). Después, el diagnóstico: $\hat R\le1{,}01$ (R-hat, el diagnóstico de convergencia entre cadenas), tamaño efectivo alto y cero divergencias. Si falla, se reparametriza y se vuelve a muestrear; si pasa, comprobación predictiva posterior ([cap. 6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html)) y decisión.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#10-diagrama-4))

**Ejemplo 10.6** (la curva de degradación con Metropolis). Con previas $K\sim N(30;\,10^2)$ restringida a $K>0$, $m\sim N(800;\,400^2)$, $\log s\sim N(\log200;\,0{,}5^2)$ y $\sigma$ seminormal de escala 2, la posterior tiene cuatro parámetros: ya no conviene la malla. Un Metropolis de paseo aleatorio en $(K,m,\log s,\log\sigma)$ con 60 000 iteraciones y semilla 2026 da techo $K$ 24,92 (24,12; 25,78), punto medio 796 (774; 819) ciclos, escala 178 (161; 196) y $\sigma$ 0,56. Muestrear $\log s$ y $\log\sigma$ en lugar de $s$ y $\sigma$ evita proponer valores negativos; la densidad de $\log\sigma$ lleva el jacobiano $\sigma$, como en el [cap. 3](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html). La banda creíble del 95 % de la curva mide 1,34 puntos a 1500 ciclos.

> **Laboratorio interactivo: Curva de crecimiento logístico: mira la nube de curvas posteriores y cómo se ensancha donde no hay datos**
>
> El laboratorio muestrea la posterior de [(10.2)](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#eq:bay10-logis3) con Metropolis por componentes (semilla 2026, 24 000 iteraciones) y dibuja una nube de curvas y su banda del 95 % hasta 2500 ciclos. Con «Datos hasta el ciclo» quitas los puntos del final. Con los 16 puntos, la banda es angosta hasta 1500 ciclos y apenas se abre después. «Solo hasta 700 ciclos» deja los datos antes del punto medio: la nube se abre en abanico, el techo va de unos 16 a unos 46 % y lo que queda de él lo pone la previa. Compara el ancho de la banda a 2000 ciclos en los dos casos.
>
> Modelo: pérdida = K/(1 + e^(−(c − m)/s)) + ruido N(0, σ²). Previas: K ~ N(30; 10²) con K > 0, m ~ N(800; 400²), log s ~ N(log 200; 0,5²), σ seminormal de escala 2. Metropolis por componentes con pasos que se ajustan en el calentamiento: 24 000 iteraciones, se descartan 6000.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#10-lab-1

*Diagrama: **Dos nubes de curvas posteriores.** Cuarenta curvas de la posterior de la degradación, de 0 a 2000 ciclos. Con los 16 puntos, casi se superponen; la banda a 1500 ciclos mide 1,3 puntos. Con los ocho puntos hasta 700 ciclos, el abanico se abre después de los datos y la banda a 1500 ciclos mide unos 26 puntos.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#10-diagrama-5))

## Regresión logística y de Poisson bayesianas

**Definición 10.7** (regresión logística y de Poisson bayesianas). La **regresión logística bayesiana** es $y_i\mid\beta\sim\text{Bernoulli}(p_i)$ con $\operatorname{logit}p_i=x_i^\top\beta$ y una previa $\pi(\beta)$. La **regresión de Poisson bayesiana** es $y_i\mid\beta\sim\text{Poisson}(\lambda_i)$ con $\log\lambda_i=x_i^\top\beta+\log t_i$, donde $t_i$ es la **exposición** (*exposure*, el tiempo o el número de unidades observadas) y $\log t_i$ es el **término de compensación** (*offset*), con coeficiente fijo en 1.

Un coeficiente de la logística se lee en momios (*odds*): sumar 1 a $x_j$ multiplica los momios $p/(1-p)$ por $e^{\beta_j}$. En la Poisson se lee en tasas: multiplica $\lambda$ por $e^{\beta_j}$. La previa vive en esa escala, y una normal muy ancha no es «neutral»: $\beta\sim N(0;\,100^2)$ pone casi toda la probabilidad en curvas que saltan de 0 a 1, como vio el [cap. 3](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html). Por eso se usan **previas débilmente informativas** (*weakly informative priors*) como $N(0;\,2{,}5^2)$ sobre covariables centradas y escaladas, en la línea de Gelman y coautores (2008); rstanarm usa por omisión normales de escala 2,5 ajustadas a la escala de cada covariable.

La banda creíble de la probabilidad predicha se arma curva por curva: para cada muestra $(\alpha^{(s)},\beta^{(s)})$ se calcula $p^{(s)}(T)=\operatorname{logit}^{-1}(\alpha^{(s)}+\beta^{(s)}(T-50)/10)$ y, en cada $T$, se toman los cuantiles 2,5 % y 97,5 %. En el banco mide 0,07 a 40 °C, **0,45 a 54 °C** y 0,007 a 80 °C. Es más ancha donde la curva sube, no donde faltan datos: a 80 °C no hay ninguna celda, pero cualquier curva plausible ya llegó a 1. La incertidumbre está en dónde sube la curva y con qué pendiente, y eso se nota en el tramo de subida.

*Diagrama: **El banco y su banda creíble.** La proporción de celdas que fallaron en cada temperatura probada (de 0/6 a 30 °C a 5/5 a 70 °C), la probabilidad media posterior y su banda del 95 % de 20 a 90 °C. Las rayas marcan el ancho de la banda a 40, 54 y 80 °C: 0,07, 0,45 y 0,007. La línea vertical es $T_{50}\approx53{,}9$ °C.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#10-diagrama-3))

### Práctica (en la terminal): Una regresión logística bayesiana con Bambi (o con brms en R) y su banda creíble

Vas a ajustar la logística del banco con Bambi, que escribe el modelo con una fórmula como R y lo muestrea con PyMC, y a graficar la probabilidad predicha con su banda. Trabaja en la carpeta `estadistica-bayesiana` del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html), con el entorno activado:

```
# Windows
cd $HOME\estadistica-bayesiana
.venv\Scripts\activate

# macOS y Linux
cd ~/estadistica-bayesiana
source .venv/bin/activate
```

1. Instala Bambi (trae PyMC y ArviZ, que ya tienes):

```
python -m pip install bambi
```

2. Guarda este programa como `logistica_banco.py` en la carpeta.

```
"""Regresión logística bayesiana de las 60 celdas del banco, con Bambi.

Uso: python logistica_banco.py   (en la carpeta estadistica-bayesiana, junto a celdas.py)
"""
import time

import arviz as az
import bambi as bmb
import matplotlib.pyplot as plt
import numpy as np
from celdas import cargar

d = cargar("banco")
d["x"] = (d["temperatura"] - 50) / 10          # temperatura centrada en 50 °C, en decenas de grados
previas = {"Intercept": bmb.Prior("Normal", mu=0, sigma=2.5),
           "x": bmb.Prior("Normal", mu=0, sigma=2.5)}
modelo = bmb.Model("falla ~ x", d, family="bernoulli", priors=previas)
print(modelo)

t0 = time.time()
post = modelo.fit(draws=1000, tune=1000, chains=4, cores=1, random_seed=2026)
print(f"muestreo: {time.time() - t0:.0f} s")
print(az.summary(post, var_names=["Intercept", "x"]))

a = post.posterior["Intercept"].values.ravel()
b = post.posterior["x"].values.ravel()
t50 = 50 - 10 * a / b
print("temperatura del 50 %:", np.round(np.mean(t50), 2), np.round(np.quantile(t50, [0.025, 0.975]), 2))

T = np.arange(20, 91)
p = 1 / (1 + np.exp(-(a[:, None] + b[:, None] * (T - 50) / 10)))   # una curva por muestra
media, lo, hi = p.mean(0), np.quantile(p, 0.025, 0), np.quantile(p, 0.975, 0)
for t in [40, 50, 54, 60, 80]:
    i = t - 20
    print(f"P(falla) a {t} °C: {media[i]:.3f}  banda 95 % ({lo[i]:.3f}; {hi[i]:.3f})  ancho {hi[i] - lo[i]:.3f}")

plt.fill_between(T, lo, hi, alpha=0.3, label="banda creíble del 95 %")
plt.plot(T, media, label="probabilidad media posterior")
plt.scatter(d["temperatura"], d["falla"], s=14, color="k", alpha=0.6, label="celdas del banco")
plt.axvspan(30, 70, color="0.9", zorder=0, label="rango probado")
plt.xlabel("temperatura (°C)")
plt.ylabel("P(falla)")
plt.legend()
plt.title("Logística bayesiana: la banda es más ancha donde la curva sube")
plt.savefig("logistica_banco.png", dpi=120)
plt.show()
```

3. Ejecútalo:

```
python logistica_banco.py
```

4. En R (opcional), con brms, que escribe el modelo en Stan y lo compila. brms y rstan **no** corren en webR, porque necesitan un compilador de C++: hace falta R instalado con su cadena de compilación (Rtools en Windows). Guárdalo como `logistica_banco.R` y córrelo con `Rscript logistica_banco.R`:

```
library(brms)
d <- read.csv("banco.csv")
d$x <- (d$temperatura - 50) / 10
previas <- prior(normal(0, 2.5), class = "b")          # para Intercept y x
fit <- brm(falla ~ 0 + Intercept + x, data = d, family = bernoulli(),
           prior = previas, chains = 4, iter = 2000, warmup = 1000, seed = 2026)
summary(fit)
nuevas <- data.frame(temperatura = 20:90)
nuevas$x <- (nuevas$temperatura - 50) / 10
p <- fitted(fit, newdata = nuevas)                    # Estimate, Q2.5 y Q97.5 de P(falla)
plot(nuevas$temperatura, p[, "Estimate"], type = "l", ylim = c(0, 1),
     xlab = "temperatura (°C)", ylab = "P(falla)")
lines(nuevas$temperatura, p[, "Q2.5"], lty = 2)
lines(nuevas$temperatura, p[, "Q97.5"], lty = 2)
points(d$temperatura, d$falla)
```

**Qué observar:** `az.summary` da para `Intercept` media $-1{,}31$ y desviación 0,57, y para `x` media 3,37 y desviación 0,82, con $\hat R=1{,}00$ y unos 1800 de tamaño efectivo; son las cifras de la malla del texto, con error de Monte Carlo (ArviZ muestra por omisión intervalos del 89 %). La temperatura del 50 % sale 53,9 °C, entre 50,9 y 56,9. La banda mide 0,065 de ancho a 40 °C, 0,364 a 50 °C, **0,452 a 54 °C**, 0,282 a 60 °C y 0,006 a 80 °C: es más ancha donde la curva sube, porque ahí un cambio chico en la pendiente o en el punto medio mueve mucho la probabilidad; en los extremos, todas las curvas plausibles coinciden en 0 o en 1, aunque a 80 °C no haya datos.

**Observación 10.8** (PyMC en Windows). En Windows sin compilador de C, PyTensor (el motor de cálculo de PyMC) avisa que usa su versión en Python puro («g++ not available»): funciona, solo más lento. En la máquina en que se probó esta práctica, las cuatro cadenas de 2000 iteraciones tardaron unos 8 segundos en total.

**Ejemplo 10.9** (la regresión de Poisson de las fallas por día). Datos simulados (semilla 2026): doce días con la temperatura del cuarto de formación entre 18 y 40 °C, de 2 en 2, y sus fallas, **0, 1, 1, 2, 1, 6, 1, 2, 1, 2, 3, 8**, generadas con $\log\lambda=0{,}7+0{,}7(T-29)/10$. Con $\log\lambda_i=\alpha+\beta(T_i-29)/10$, $\alpha\sim N(0;\,1{,}5^2)$ y $\beta\sim N(0;\,1)$, la malla da $E(\beta\mid y)=0{,}801$, 95 % (0,246; 1,380): por cada 10 °C la tasa se multiplica por $e^\beta$, entre 1,28 y 3,98. La tasa a 40 °C es 4,84 fallas por día (2,57; 7,95) y, extrapolada a 45 °C, 7,52 (3,03; 15,03).

*Diagrama: **La Poisson en la escala del conteo.** Los doce días con sus conteos, la tasa media posterior $\lambda(T)$ y su banda del 95 %; la línea discontinua es la tasa verdadera de la simulación. A la derecha de 40 °C, sin datos, la banda se abre: a 45 °C va de unas 3 a unas 15 fallas por día.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#10-diagrama-6))

> **Laboratorio interactivo: Regresión de Poisson: arrastra los conteos observados y mira la tasa posterior y su banda en la escala del conteo**
>
> Los doce puntos son los días del ejemplo, y cada uno se arrastra hacia arriba o hacia abajo (también con el dedo). La posterior se recalcula en una malla de 81 × 81 centrada en su moda, y la gráfica dibuja la tasa media y su banda del 95 % de 15 a 46 °C; la casilla agrega la banda predictiva de los conteos de un día nuevo, más ancha porque suma el azar de la Poisson. Sube el conteo del día de 40 °C y mira cuánto se levanta la banda a 45 °C. «Todos los días con 2 fallas» quita la relación con la temperatura: la pendiente se centra en cero.
>
> Modelo: fallas ~ Poisson(λ), log λ = α + β·(T − 29)/10, con α ~ N(0; 1,5²) y β ~ N(0; 1²). La posterior se calcula en una malla de 81 × 81 centrada en su moda. Arrastra un punto (o toca su columna) para cambiar el conteo de ese día.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#10-lab-4

## Identificabilidad y posteriores con crestas

**Definición 10.10** (identificabilidad). Un modelo $\{p(y\mid\theta):\theta\in\Theta\}$ es **identificable** (*identifiable*) si $\theta_1\ne\theta_2$ implica $p(\cdot\mid\theta_1)\ne p(\cdot\mid\theta_2)$: parámetros distintos dan distribuciones distintas de los datos.

El ejemplo más simple de lo contrario: $y_i=a\,b\,x_i+\varepsilon_i$. Solo el producto $ab$ cambia la distribución de $y$; todos los pares con el mismo producto dan la misma verosimilitud, que forma una cresta en forma de hipérbola. Un ejemplo menos obvio es la logística de tres parámetros con datos que terminan antes del punto medio: no son exactamente iguales las curvas con techos distintos, pero sí casi iguales en el tramo observado. A eso se le llama **identificabilidad débil** (*weak identifiability*).

**Proposición 10.11** (lo que los datos no ven, lo decide la previa). Sea $\theta=(\phi,\psi)$ y supón que la verosimilitud depende de $\theta$ solo a través de $\phi$: $p(y\mid\phi,\psi)=p(y\mid\phi)$. Entonces $\pi(\psi\mid\phi,y)=\pi(\psi\mid\phi)$: la posterior condicional de $\psi$ es la previa condicional, para cualquier cantidad de datos.

**Demostración · [Proposición 10.11](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#bay10-cresta).** Por Bayes, $\pi(\phi,\psi\mid y)=\pi(\phi,\psi)\,p(y\mid\phi)/m(y)$. La marginal de $\phi$ es $\pi(\phi\mid y)=\int\pi(\phi,\psi\mid y)\,d\psi=p(y\mid\phi)\,\pi(\phi)/m(y)$, porque $\int\pi(\phi,\psi)\,d\psi=\pi(\phi)$. Dividiendo, $\pi(\psi\mid\phi,y)=\pi(\phi,\psi)/\pi(\phi)=\pi(\psi\mid\phi)$. En $y=abx$, con $\phi=ab$ y $\psi=a$ (para $a\neq0$ el cambio de variables es biyectivo), los datos fijan $ab$ y la posición a lo largo de la hipérbola la reparte la previa. $\blacksquare$

∎

Dos consecuencias. Con una previa propia, la posterior de un modelo no identificable es propia y se puede muestrear, pero lo que dice de $\psi$ es la previa; no es un error que haya que esconder, es una pregunta que estos datos no contestan. Y con una previa plana sobre $\psi$ la posterior es impropia, y un muestreador caminaría para siempre por la cresta.

*Diagrama: **Un modelo no identificable.** En el plano $(a,b)$, la verosimilitud de $y=abx+\varepsilon$ es una cresta en la hipérbola $ab=2$. Los círculos discontinuos son la previa $N(0,1)$ en $a$ y en $b$; la posterior queda en los trozos de la hipérbola más cercanos al origen. A través de la cresta mandan los datos; a lo largo, la previa.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#10-diagrama-8))

La **separación perfecta** es un caso extremo, propio de la logística.

**Definición 10.12** (separación perfecta). Los datos de una logística tienen **separación perfecta** (*complete separation*) si existe $\beta^*$ con $x_i^\top\beta^*>0$ para todo $i$ con $y_i=1$ y $x_i^\top\beta^*<0$ para todo $i$ con $y_i=0$: un hiperplano deja las fallas de un lado y las no fallas del otro.

**Proposición 10.13** (separación: sin máximo, posterior impropia con previa plana, propia con previa propia). Con separación perfecta: (a) la verosimilitud de la logística no alcanza su supremo, que es 1, así que el estimador de máxima verosimilitud no existe; (b) con previa plana, $\int L(\beta)\,d\beta=\infty$ y la posterior es impropia; (c) con cualquier previa propia, la posterior es propia.

**Demostración · [Proposición 10.13](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#bay10-sep).** (a) Sea $\delta=\min_i|x_i^\top\beta^*|>0$. Para $t>0$, cada factor de $L(t\beta^*)$ vale $\operatorname{logit}^{-1}(t\,x_i^\top\beta^*)$ si $y_i=1$ o $1-\operatorname{logit}^{-1}(t\,x_i^\top\beta^*)$ si $y_i=0$, y en los dos casos es al menos $\operatorname{logit}^{-1}(t\delta)$, que tiende a 1. Así $\sup L=1$, pero $L(\beta)<1$ en todo $\beta$ porque cada factor es menor que 1: el supremo no se alcanza. (b) Sea $R=\max_i\|x_i\|$ y considera el cilindro $C=\{t\beta^*+u:\ t\ge1,\ \|u\|\le\delta/(2R)\}$, de volumen infinito. En $C$, $|x_i^\top u|\le\delta/2$, así que $x_i^\top(t\beta^*+u)$ tiene el signo correcto con valor absoluto al menos $t\delta-\delta/2\ge\delta/2$. Entonces $L\ge[\operatorname{logit}^{-1}(\delta/2)]^n>0$ en $C$ y $\int L\ge[\operatorname{logit}^{-1}(\delta/2)]^n\operatorname{vol}(C)=\infty$. (c) Como $0<L\le1$, $0<\int L(\beta)\pi(\beta)\,d\beta\le\int\pi=1$, y la posterior $L\pi/\int L\pi$ es una densidad. $\blacksquare$

∎

**Ejemplo 10.14** (once celdas separadas). Cinco celdas no fallan a 40, 42, 44, 46 y 48 °C; seis fallan a 50, 52, 54, 56, 58 y 52 °C. Una temperatura de 49 °C las separa. Un ajuste por máxima verosimilitud se detiene donde el optimizador se cansa ($\hat\beta\approx108$ por 10 °C, con log-verosimilitud $-0{,}00004$) y su error estándar es enorme. Con $\alpha,\beta\sim N(0;\,s^2)$, la malla da para $\beta$: con $s=1$, media 1,56 (0,05; 3,15); con $s=2{,}5$, media 4,24 (1,30; 7,70); con $s=10$, media 14,3 (4,5; 28,0). Con previa plana, en una malla que llega a $\beta=120$ la media sale 80 y se pega al borde: si la malla llegara a 1000, sería mayor. Cuando los datos se separan, el valor de $\beta$ lo pone la previa, y eso hay que decirlo.

*Diagrama: **Separación perfecta.** A la izquierda, las once celdas con la recta de 49 °C que las separa. A la derecha, en función de $\beta$, la log-verosimilitud perfilada sube hacia 0 sin máximo; las posteriores con previa $N(0;\,2{,}5^2)$ y $N(0;\,10^2)$ tienen su pico cerca de 4 y de 12.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#10-diagrama-9))

> **Laboratorio interactivo: Contraejemplo de separación perfecta: en una logística, mueve un punto hasta separar las clases y mira la posterior del coeficiente desbocarse hasta que la previa la contiene**
>
> Diez celdas fijas (cinco no fallan de 40 a 48 °C y cinco fallan de 50 a 58 °C) y una celda que falla, cuya temperatura mueves con el deslizador o arrastrándola. Abajo, la posterior marginal de $\beta$ en una malla hasta 120 y el perfil de la verosimilitud. Mientras la celda móvil esté por debajo de 48 °C, las clases se solapan y el perfil tiene pico. Llévala más allá: el perfil sube sin parar, y con previa plana la posterior se amontona contra el borde de la malla. Cambia a $N(0;\,2{,}5^2)$ y mira cómo la previa la contiene.
>
> Modelo: logit P(falla) = α + β·(T − 50)/10. La posterior se calcula en una malla de α entre −30 y 30 y β entre −5 y 120. Si la celda móvil queda a más de 48 °C, una temperatura separa las que fallan de las que no: es la separación perfecta. Arrastra también la celda en la gráfica de arriba.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#10-lab-5

## Reparametrizar para que el muestreador funcione

Una **reparametrización** (*reparameterization*) cambia las coordenadas en que se describe el mismo modelo: $\phi=g(\theta)$ con $g$ biyectiva. La posterior no cambia; cambia su forma en los ejes en que camina el muestreador. Si se pone la previa sobre $\theta$ y se muestrea $\phi$, la densidad de $\phi$ lleva el **jacobiano** (*Jacobian*) $|\det Dg^{-1}(\phi)|$, por el cambio de variables del [cap. 3](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html); si $g$ es lineal, el jacobiano es constante y no importa.

En el banco, la parametrización sin centrar $\operatorname{logit}p=a+bT$ y la centrada $\alpha+\beta(T-50)/10$ se relacionan por $\alpha=a+50b$ y $\beta=10b$, una transformación lineal. Las dos describen las mismas curvas, pero en $(a,b)$ la posterior es una cresta con correlación $-0{,}994$, y en $(\alpha,\beta)$, una elipse con correlación $-0{,}52$. La razón es geométrica: con $T$ entre 30 y 70, la ordenada al origen $a$ es el logit a 0 °C, muy lejos de los datos, y cualquier cambio de pendiente la arrastra.

**Proposición 10.15** (centrar en la media ponderada quita la correlación de la información de Fisher). En una logística con ordenada al origen y una covariable, $\eta_i=\alpha+\beta(x_i-c)$, la matriz de información observada en $(\alpha,\beta)$ es

$$
I=\sum_iw_i\begin{pmatrix}1 & x_i-c\\ x_i-c & (x_i-c)^2\end{pmatrix},\qquad w_i=p_i(1-p_i),
$$

y es diagonal si y solo si $c=\sum_iw_ix_i/\sum_iw_i$.

**Demostración · [Proposición 10.15](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#bay10-centrar).** Por la demostración de [Teorema 10.4](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#bay10-concava), sin la previa, la hessiana de la log-verosimilitud es $-\sum_ib''(\eta_i)z_iz_i^\top$ con $z_i=(1,\ x_i-c)^\top$ y $b''(\eta_i)=p_i(1-p_i)=w_i$; la información es su opuesta, que es la matriz del enunciado. Su término fuera de la diagonal es $\sum_iw_i(x_i-c)=\sum_iw_ix_i-c\sum_iw_i$, que se anula si y solo si $c$ es la media ponderada. $\blacksquare$

∎

Por la aproximación de Laplace del [cap. 5](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html), la covarianza posterior es aproximadamente la inversa de la información más la precisión de la previa; con información diagonal, la correlación posterior es casi nula. Las celdas que más pesan son las de $p$ cerca de 0,5, de 50 a 58 °C: la media ponderada queda cerca de 54 °C. Centrar en 50 ya baja la correlación de $-0{,}994$ a $-0{,}52$.

*Diagrama: **La misma posterior en dos parametrizaciones.** Las regiones del 50 % y del 95 % de la posterior del banco. A la izquierda, en $(a,b)$ sin centrar, una aguja diagonal con correlación $-0{,}994$; a la derecha, en $(\alpha,\beta)$ centrada, una elipse con correlación $-0{,}52$.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#10-diagrama-7))

> **Laboratorio interactivo: Una posterior con cresta: cambia la parametrización y mira cómo mejora la mezcla de la cadena**
>
> El laboratorio corre 4000 iteraciones de un Metropolis de paseo aleatorio con una propuesta redonda de tamaño $h$ sobre la posterior del banco, en la parametrización que elijas. Arriba ves la posterior y los primeros 400 pasos de la cadena; abajo, la traza de la pendiente por grado. La lectura da la aceptación, la autocorrelación de un paso y el **tamaño efectivo de muestra** (ESS, *effective sample size*) de la pendiente. Busca el mejor $h$ en la parametrización sin centrar y compáralo con el de la centrada: la cresta obliga a pasos tan cortos que la cadena casi no avanza.
>
> La posterior es la misma en las dos parametrizaciones (α = a + 50b, β = 10b; las previas son N(0; 2,5²) sobre α y β). Solo cambian los ejes en que camina el muestreador: la propuesta es una normal redonda de desviación h en cada coordenada.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#10-lab-2

Otras reparametrizaciones con el mismo espíritu: escribir la logística como $\beta(T-T_{50})/10$, con $T_{50}$ como parámetro, para poner la previa donde se entiende; la **descomposición QR** (*QR decomposition*) de la matriz de diseño, que Stan recomienda cuando hay varias covariables correlacionadas; los logaritmos de los parámetros positivos; y, en los modelos jerárquicos del [cap. 11](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html), la parametrización no centrada. Ninguna cambia el modelo; todas cambian lo que el muestreador tiene que recorrer.

*Diagrama: **Qué hacer si el muestreador avisa.** Ante divergencias, $\hat R>1{,}01$ o un ESS bajo: primero centrar y escalar las covariables; después mirar el gráfico de pares. Una cresta recta pide reparametrizar (punto medio y pendiente, QR); un embudo, la parametrización no centrada; una cresta sin fin, revisar la identificabilidad y la previa. Se vuelve a muestrear y a diagnosticar. Solo al final se sube `target_accept`, que acorta el paso y alarga el cálculo.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#10-diagrama-10))

> **En la práctica.** **Curvas, conteos y fallas en la industria.** Las curvas dosis-respuesta de la toxicología (la dosis letal media, la $T_{50}$ de este capítulo con otra variable) y las de crecimiento de la biología se ajustan con modelos no lineales bayesianos en Stan, `brms` o PyMC; la farmacometría usa el mismo esquema con ecuaciones diferenciales. En confiabilidad, las **pruebas aceleradas** (*accelerated life testing*) calientan componentes, como el banco de la fábrica, y extrapolan a la temperatura de uso con modelos de Arrhenius; los fabricantes de baterías combinan esos ensayos con previas de la experiencia para estimar la vida útil, y los modelos de degradación alimentan el mantenimiento predictivo. Las aseguradoras modelan la frecuencia de siniestros con regresiones de Poisson con exposición. En Python, Bambi escribe `bmb.Model("falla ~ x", d, family="bernoulli")` y `family="poisson"`; en R, `brms` y `rstanarm` hacen lo mismo sobre Stan. Las pruebas A/B bayesianas con covariables son logísticas como estas.

## Ejercicios

**Ejercicio 10.1** ★☆☆. En la curva [(10.2)](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#eq:bay10-logis3), calcula $f(m)$, $f(m+s)/K$ y la pendiente $f'(m)$.

**Pista.** $f'(c)=\frac{K}{s}\,u(1-u)$ con $u=1/(1+e^{-(c-m)/s})$.

**Solución.** $f(m)=K/2$; $f(m+s)/K=1/(1+e^{-1})=0{,}731$; $f'(m)=\frac Ks\cdot\frac12\cdot\frac12=K/(4s)$. Con $K=24{,}87$ y $s=177{,}4$, la pendiente es 0,035 puntos por ciclo, unos 3,5 puntos cada 100 ciclos.

**Ejercicio 10.2** ★☆☆. Con la media posterior $\beta=3{,}37$ por 10 °C, ¿por cuánto se multiplican los momios de falla al pasar de 50 a 55 °C? Si a 50 °C la probabilidad es 0,23, ¿cuál es a 55 °C, con esa pendiente?

**Pista.** 5 °C son media decena: el factor es $e^{3{,}37/2}$.

**Solución.** $e^{1{,}685}=5{,}39$. Los momios a 50 °C son $0{,}23/0{,}77=0{,}299$; a 55 °C, $0{,}299\cdot5{,}39=1{,}61$, y la probabilidad es $1{,}61/2{,}61=0{,}62$.

**Ejercicio 10.3** ★★☆. Demuestra que en la regresión de Poisson con enlace logarítmico y previa $\beta\sim N(0,\tau^2I)$, el MAP satisface $\sum_i(y_i-\lambda_i)x_i=\beta/\tau^2$, y explica qué ecuación queda con $\tau\to\infty$.

**Pista.** Iguala a cero el gradiente de la demostración de [Teorema 10.4](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#bay10-concava) con $b'(\eta)=e^\eta$.

**Solución.** El gradiente es $\sum_i(y_i-e^{x_i^\top\beta})x_i-\beta/\tau^2$; igualarlo a cero da la ecuación. Con $\tau\to\infty$ queda $\sum_i(y_i-\lambda_i)x_i=0$, la ecuación de verosimilitud de la Poisson: si hay ordenada al origen, la suma de los $\lambda_i$ ajustados iguala a la suma de los conteos.

**Ejercicio 10.4** ★★☆. Calcula la hessiana de la log-verosimilitud de $y_i=a\,b\,x_i+\varepsilon_i$ (con $\sigma$ conocida) en un punto con $\sum(y_i-abx_i)x_i=0$, y muestra que es singular.

**Pista.** La verosimilitud depende de $(a,b)$ solo a través de $\phi=ab$; usa la regla de la cadena.

**Solución.** Con $\ell=-\frac1{2\sigma^2}\sum(y_i-\phi x_i)^2$, $\partial\ell/\partial\phi=\frac1{\sigma^2}\sum(y_i-\phi x_i)x_i$ y $\partial^2\ell/\partial\phi^2=-S/\sigma^2$, $S=\sum x_i^2$. En un punto con $\partial\ell/\partial\phi=0$, la hessiana en $(a,b)$ es $\frac{\partial^2\ell}{\partial\phi^2}\nabla\phi\nabla\phi^\top=-\frac{S}{\sigma^2}\begin{pmatrix}b^2&ab\\ab&a^2\end{pmatrix}$, de determinante 0: es plana en la dirección $(a,-b)$, tangente a la hipérbola.

**Ejercicio 10.5** ★★☆. Demuestra que en una logística sin covariables ($\operatorname{logit}p=\alpha$) con todos los $y_i=1$ hay separación, y que con previa $\alpha\sim N(0;\,s^2)$ la moda posterior satisface $n(1-p)=\alpha/s^2$.

**Pista.** Con $\beta^*=1$ (el coeficiente de la columna de unos), $x_i^\top\beta^*=1>0$ para todos.

**Solución.** Todas las observaciones son 1 y $x_i^\top\beta^*=1>0$: separación. La log-posterior es $n\log p-\alpha^2/(2s^2)$ con $p=\operatorname{logit}^{-1}\alpha$; su derivada es $n(1-p)-\alpha/s^2$, que se anula donde dice el enunciado: hay moda finita porque el término de la previa crece sin cota.

**Ejercicio 10.6** ★★☆. En el banco, las celdas con $p_i$ cerca de 0,5 son las de 50 a 58 °C. Explica, con [Proposición 10.15](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#bay10-centrar), por qué centrar en 54 °C daría una correlación aún menor que centrar en 50 °C, y por qué centrar en la media de las temperaturas probadas (50 °C) ya ayuda tanto.

**Pista.** Mira dónde están los pesos $w_i=p_i(1-p_i)$ y qué pasaba con $c=0$.

**Solución.** La correlación se anula cuando $c$ es la media de las $x_i$ ponderada por $w_i$, y los pesos grandes están entre 50 y 58 °C, así que esa media queda cerca de 54. Con $c=0$ (sin centrar), $\sum w_i(x_i-c)$ es enorme frente a la raíz de los términos diagonales y la correlación es casi $-1$; con $c=50$ queda un desajuste de unos 4 °C, chico frente a la dispersión de las temperaturas con peso, y la correlación baja a $-0{,}52$.

**Ejercicio 10.7** ★★★. Demuestra que en una logística con separación perfecta y previa $\beta\sim N(0,s^2I)$ la moda posterior existe y es única, aunque el estimador de máxima verosimilitud no exista.

**Pista.** La log-posterior es continua, estrictamente cóncava por [Teorema 10.4](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#bay10-concava), y $\log L\le0$. Mira qué hace cuando $\|\beta\|\to\infty$.

**Solución.** Sea $h(\beta)=\log L(\beta)-\|\beta\|^2/(2s^2)$. Como $\log L\le0$, $h(\beta)\le-\|\beta\|^2/(2s^2)$, que tiende a $-\infty$. Toma $R$ con $-R^2/(2s^2)<h(0)$: fuera de la bola cerrada $B_R$, $h<h(0)$, así que el supremo de $h$ es el de $h$ en $B_R$, un compacto donde la función continua $h$ alcanza su máximo. Existe la moda, y por la concavidad estricta de [Teorema 10.4](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#bay10-concava) es única. La previa hace lo que la verosimilitud sola no puede: pone un techo que baja en todas las direcciones.

**Ejercicio 10.8** ★★★. Con la previa sobre $(a,b)$ de la logística sin centrar, ¿qué previa induce sobre $(\alpha,\beta)$ centrada? Si se ponen $a\sim N(0;\,2{,}5^2)$ y $b\sim N(0;\,2{,}5^2)$ independientes, ¿son independientes $\alpha=a+50b$ y $\beta=10b$? Calcula su correlación previa y di qué previa está asumiendo, sin querer, sobre el logit a 50 °C.

**Pista.** Una transformación lineal de normales es normal; calcula la matriz de covarianzas $A\Sigma A^\top$.

**Solución.** $\operatorname{Var}\alpha=2{,}5^2(1+2500)=15\,631$, $\operatorname{Var}\beta=625$, $\operatorname{Cov}=2{,}5^2\cdot500=3125$; la correlación es $3125/\sqrt{15\,631\cdot625}=0{,}9998$. La previa «débil» sobre $b$ por grado dice que el logit a 50 °C tiene desviación 125: probabilidades de falla prácticamente 0 o 1. La escala de la previa debe pensarse en la de la covariable: por eso se centra y escala antes de poner la previa.

## Con la IA

### Prompt para la IA: Escribe mi modelo no lineal en PyMC

```
Te voy a describir una curva que quiero ajustar (la fórmula, qué significa cada parámetro y en qué unidades están los datos). Ayúdame a elegir previas débilmente informativas en la escala de cada parámetro, a decidir qué parámetros conviene muestrear en logaritmo y a escribir el modelo en PyMC. Después, dime qué gráficos y qué diagnósticos de ArviZ revisar y qué haría si aparece una cresta en el gráfico de pares.
```

### Prompt para la IA: Revisa mi demostración de la concavidad

```
Te voy a pasar mi demostración de que la log-posterior de una regresión de Poisson con previa normal es estrictamente cóncava. Revisa el cálculo de la hessiana y el argumento de unicidad del máximo. Señala el primer error sin darme la demostración completa.
```

## La idea clave

Un modelo no lineal o un GLM tiene una verosimilitud que se escribe sin problema pero no se combina con ninguna previa en una familia conocida: la posterior se evalúa punto por punto, sin su constante, y se recorre con una malla o con MCMC. Con enlace canónico y previa normal tiene una sola cima; la temperatura del 50 % del banco, 53,9 °C entre 51,0 y 56,9, sale de una malla de dos parámetros, y la curva de degradación, de un Metropolis de cuatro. Lo que el muestreador sufre son las crestas: parámetros que los datos no separan, datos que separan las clases y parametrizaciones que tuercen la posterior. La previa contiene lo que los datos no ven, y centrar o reparametrizar endereza lo que el muestreador tiene que caminar. **Si se puede escribir la verosimilitud, se puede hacer inferencia bayesiana: el cálculo lo pone el muestreador.**

## Pruébate

### Pruébate

- **¿Por qué la curva $a\,e^{bx}$ no tiene fórmula cerrada para su máximo si es lineal en $a$?**
  Respuesta: Porque el mejor $a$ para cada $b$ sí tiene fórmula, pero la ecuación de $b$ no se despeja: basta un parámetro no lineal.
- **¿Qué garantiza que la posterior de una logística con previa normal tenga una sola moda?**
  Respuesta: Que la log-posterior es estrictamente cóncava: la hessiana es $-\sum p_i(1-p_i)x_ix_i^\top-\Sigma_0^{-1}$, definida negativa.
- **¿Dónde es más ancha la banda creíble de la probabilidad de falla del banco y por qué?**
  Respuesta: Cerca de 54 °C, donde la curva sube: ahí pequeños cambios de pendiente o de punto medio mueven mucho la probabilidad.
- **¿Qué aprende la posterior sobre un parámetro que la verosimilitud no ve?**
  Respuesta: Nada: su posterior condicional es su previa condicional.
- **¿Qué pasa con la máxima verosimilitud de una logística con separación perfecta?**
  Respuesta: No existe: la verosimilitud se acerca a 1 sin alcanzarlo al crecer el coeficiente.
- **¿Por qué centrar la temperatura mejora la mezcla de un Metropolis?**
  Respuesta: Porque quita la correlación entre ordenada al origen y pendiente: la cresta se vuelve una elipse y un mismo paso sirve en todas las direcciones.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es la previa de Cauchy con escala 2,5 que propusieron Gelman y coautores para la logística y por qué cola pesada?
   Pista: busca «weakly informative default prior logistic regression Cauchy 2.5».
2. ¿Qué es el método de Firth y cómo se relaciona con la previa de Jeffreys en la logística con separación?
   Pista: busca «Firth bias reduction logistic regression Jeffreys prior».
3. ¿Qué es la sobredispersión en un conteo y cómo la tratan la binomial negativa y el efecto aleatorio por observación?
   Pista: busca «overdispersion Poisson regression negative binomial observation-level random effect».
4. ¿Cómo es el modelo de Arrhenius que usan las pruebas aceleradas de vida para extrapolar de la temperatura del ensayo a la de uso?
   Pista: busca «Arrhenius model accelerated life testing activation energy».
5. ¿Qué es un modelo no lineal de efectos mixtos y cómo lo usan la farmacocinética y Stan con Torsten?
   Pista: busca «nonlinear mixed effects pharmacokinetics Stan Torsten».

## Para saber más

### Para saber más

- [Bambi](https://bambinos.github.io/bambi/) · modelos bayesianos con fórmulas sobre PyMC, con ejemplos de logística y Poisson, en inglés
- [brms](https://paulbuerkner.com/brms/) · el paquete de R que escribe modelos de regresión en Stan, en inglés
- [A weakly informative default prior distribution for logistic and other regression models](https://arxiv.org/abs/0901.4011) · Gelman, Jakulin, Pittau y Su (2008), en inglés
- [Prior choice recommendations](https://github.com/stan-dev/stan/wiki/Prior-Choice-Recommendations) · recomendaciones de previas del equipo de Stan, en inglés
- [Generalized linear model](https://en.wikipedia.org/wiki/Generalized_linear_model) · el modelo lineal generalizado, en inglés
- [Separation (statistics)](https://en.wikipedia.org/wiki/Separation_%28statistics%29) · la separación perfecta y sus remedios, en inglés
- [Identifiability](https://en.wikipedia.org/wiki/Identifiability) · la identificabilidad de un modelo estadístico, en inglés
