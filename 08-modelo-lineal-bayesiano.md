---
titulo: "El modelo lineal gaussiano: del planteamiento clásico al bayesiano"
curso: "Estadística bayesiana"
posicion: "Capítulo 08 de 13"
url: https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
---

# El modelo lineal gaussiano: del planteamiento clásico al bayesiano

*La autonomía de 30 baterías baja con la temperatura de uso y con los ciclos que ya llevan: mínimos cuadrados da 13,26 − 0,0531 T − 0,1549 c. El proveedor de las celdas dice, por experiencia, que la autonomía baja 0,05 h por grado. Este capítulo junta las dos fuentes con la previa normal-gamma conjugada: la posterior de la pendiente queda en −0,0515 con intervalo creíble (−0,0680; −0,0350), la previa vale lo que unas nueve baterías ficticias, la previa g de Zellner encoge los coeficientes por el factor g/(1 + g) y la predicción de una batería nueva es una t de Student. Al final, cómo se valida todo con simulación y con validación cruzada.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html.

El material de Matemática está en proceso de curado: puede tener errores.

Hasta el [cap. 7](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html) el parámetro era uno solo: la tasa de falla $p$, la media de fallas $\lambda$ o la autonomía media $\mu$. Este capítulo abre la parte de modelos bayesianos con el más usado de todos, la regresión lineal con errores normales. El modelo y su geometría son los de [Modelos lineales](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html); lo nuevo es poner una previa sobre los coeficientes y la varianza y leer el resultado como una distribución.

**Observación 8.1** (La fábrica). Celdas Ejemplo, la fábrica ficticia de celdas de ion de litio del curso, midió la autonomía de una carga (en horas) de **30 baterías** usadas a distintas temperaturas (de 10,4 a 43,8 °C) y con distintos ciclos previos de carga (de 0 a 7,6 cientos). Es el conjunto `regresion` de `celdas.py`, generado con semilla 2026 a partir de la recta $13{,}2-0{,}045\,T-0{,}18\,c$ con error de desviación $0{,}45$; los datos son ficticios. El proveedor de las celdas, por su parte, publica en su hoja técnica que la autonomía baja **unas 0,05 h por grado** y **unas 0,2 h por cada cien ciclos**.

## El punto de partida clásico: mínimos cuadrados, pruebas t y F y predicción (desarrollado en Modelos lineales)

> **Imagínalo así.** Un taller recibe un auto y debe estimar cuánto rinde el motor. El mecánico nuevo mide treinta recorridos y saca una recta. El mecánico viejo no mide nada, pero ha visto cientos de motores de ese modelo y tiene un número en la cabeza. La estadística clásica escucha solo al nuevo. La bayesiana escucha a los dos y pesa a cada uno según cuánto sabe: si el nuevo midió poco, manda el viejo; si midió mucho, el viejo casi no cuenta.

El **modelo lineal gaussiano** (*Gaussian linear model*) es $y=X\beta+\varepsilon$ con $\varepsilon\sim N(0,\sigma^2I)$, donde $y$ tiene $n$ respuestas, $X$ es la matriz de diseño $n\times p$ de rango $p$ (la primera columna, de unos) y $\beta$ los $p$ coeficientes. En la fábrica, $y_i$ es la autonomía, $x_i=(1,\,T_i,\,c_i)$ y $p=3$.

Lo clásico está en Modelos lineales y aquí solo se recuerda. El estimador de **mínimos cuadrados ordinarios** (*ordinary least squares*, MCO) $b=(X'X)^{-1}X'y$ es la proyección de $y$ sobre el espacio columna de $X$ ([Modelos lineales, cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html)); $s^2=\text{SCE}/(n-p)$ estima $\sigma^2$ sin sesgo, con $\text{SCE}=\|y-Xb\|^2$ la suma de cuadrados del error; cada $(b_j-\beta_j)/(s\sqrt{[(X'X)^{-1}]_{jj}})$ tiene distribución $t_{n-p}$, y la prueba F de la hipótesis lineal general compara modelos anidados ([cap. 5](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html)). La regresión simple, con una sola variable, está en su [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html).

**Ejemplo 8.2** (la autonomía por mínimos cuadrados). Con las 30 baterías, $b=(13{,}2639;\ -0{,}0531;\ -0{,}1549)$, $\text{SCE}=5{,}6488$, $s=0{,}4574$ y $R^2=0{,}640$. Los errores estándar son $0{,}3128$, $0{,}0101$ y $0{,}0468$, y con $t_{27;\,0{,}975}=2{,}0518$ los intervalos del 95 % son $(12{,}6220;\ 13{,}9058)$, $(-0{,}0738;\ -0{,}0324)$ y $(-0{,}2509;\ -0{,}0589)$. La prueba F de que las dos pendientes son cero da $F=23{,}98$ con 2 y 27 grados de libertad, $p=1{,}0\cdot10^{-6}$. Para una batería nueva a 30 °C con 4 cientos de ciclos, la predicción es $11{,}0514$ h y el intervalo de predicción del 95 %, $(10{,}0952;\ 12{,}0075)$. Si se usa solo la temperatura, la recta es $12{,}8095-0{,}0601\,T$ con $s=0{,}5326$.

*Diagrama: **Las 30 baterías.** Autonomía contra temperatura, con el color según los ciclos previos: las de pocos ciclos quedan arriba. La recta con solo la temperatura y la recta del modelo completo evaluada en 4 cientos de ciclos.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#08-diagrama-1))

Todo eso responde preguntas sobre procedimientos: qué fracción de los intervalos construidos así cubriría el valor verdadero. La pregunta del ingeniero es otra: dados estos datos y lo que dice el proveedor, ¿qué tan probable es que la autonomía baje más de 0,045 h por grado? Para contestarla hace falta una previa.

## Una variable explicativa con previa normal-gamma conjugada

Con una variable, $x_i=(1,\,T_i)$ y $\beta=(\beta_0,\beta_T)$. Conviene trabajar con la **precisión** $\tau=1/\sigma^2$ (*precision*): las fórmulas suman precisiones, como en la normal-normal del [cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html).

**Definición 8.3** (previa normal-gamma del modelo lineal). La **previa normal-gamma** (*normal-gamma prior*) $\text{NG}(m_0,V_0,a_0,b_0)$ sobre $(\beta,\tau)$ es

$$
\tau\sim\text{Gamma}(a_0,b_0),\qquad \beta\mid\tau\sim N_p\!\left(m_0,\ \tau^{-1}V_0\right),\tag{8.1}
$$

con $m_0\in\mathbb R^p$, $V_0$ simétrica definida positiva y $a_0,b_0>0$ (forma y tasa). Equivale a que $\sigma^2$ tenga distribución **gamma inversa** $\text{GI}(a_0,b_0)$ (*inverse gamma*, GI), con $E(\sigma^2)=b_0/(a_0-1)$ si $a_0>1$.

La escala de la previa de $\beta$ va multiplicada por $\sigma^2$: si el ruido es grande, la previa sobre los coeficientes también se abre. Ese acoplamiento es lo que la hace conjugada, y también su debilidad, que el [cap. 9](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html) corrige con previas independientes.

**Ejemplo 8.4** (la hoja del proveedor como previa). La hoja dice $13-0{,}05\,T$. Se toma $m_0=(13;\ -0{,}05)$, $V_0=\operatorname{diag}(4;\ 0{,}0016)$, $a_0=3$ y $b_0=0{,}5$. Así $E(\sigma^2)=0{,}25$, una desviación del error cercana a 0,5 h, y con $\sigma^2=0{,}25$ la previa de la pendiente tiene desviación $\sqrt{0{,}25\cdot0{,}0016}=0{,}02$: el proveedor está bastante seguro de que la pendiente anda entre $-0{,}09$ y $-0{,}01$.

El teorema de la sección siguiente, con $p=2$, da la posterior. Con las 30 baterías y solo la temperatura: $a_n=18$, $b_n=4{,}5037$, $E(\sigma^2\mid y)=0{,}2649$; la pendiente tiene posterior $t_{36}$ centrada en $-0{,}0584$ con escala $0{,}0092$ y su intervalo creíble del 95 % es $(-0{,}0771;\ -0{,}0397)$. Mínimos cuadrados daba $-0{,}0601$ con error estándar $0{,}0115$: la posterior se corre un poco hacia el $-0{,}05$ del proveedor y se angosta, porque suma su información.

> **Laboratorio interactivo: Agrega puntos a una nube y mira la banda de rectas muestreadas de la posterior y la banda predictiva**
>
> La gráfica trae autonomía contra temperatura y la recta del proveedor. Un clic o un toque agrega una batería; «Solo 3 baterías» empieza con tres, «Quitar el último punto» deshace. Encima se dibujan 40 rectas sacadas de la posterior (con semilla, que cambia «Otra semilla») y la banda predictiva del 95 % de una batería nueva. Con la previa de referencia hacen falta 3 baterías; con la del proveedor, la banda existe aun sin datos. Agrega una batería muy lejos de la nube y mira cuánto se abren las rectas y la banda.
>
> Haz clic (o toca) dentro de la gráfica para agregar una batería en esa temperatura y esa autonomía. Empieza con 3 y agrega de a una.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#08-lab-1

## Varias variables explicativas: la posterior de los coeficientes y de la varianza

**Teorema 8.5** (posterior conjugada del modelo lineal). Si $y\mid\beta,\tau\sim N_n(X\beta,\tau^{-1}I)$ y $(\beta,\tau)\sim\text{NG}(m_0,V_0,a_0,b_0)$, entonces $(\beta,\tau)\mid y\sim\text{NG}(m_n,V_n,a_n,b_n)$ con

$$
V_n=\left(V_0^{-1}+X'X\right)^{-1},\qquad m_n=V_n\left(V_0^{-1}m_0+X'y\right),\tag{8.2}
$$

$$
a_n=a_0+\frac n2,\qquad b_n=b_0+\frac12\left(y'y+m_0'V_0^{-1}m_0-m_n'V_n^{-1}m_n\right).\tag{8.3}
$$

La idea: el exponente de la verosimilitud y el de la previa son dos formas cuadráticas en $\beta$; su suma es otra forma cuadrática, y completar el cuadrado la escribe centrada en $m_n$ más un resto que no depende de $\beta$ y que va a parar a la gamma.

**Demostración · [Teorema 8.5](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#bay08-post).** La verosimilitud es $p(y\mid\beta,\tau)\propto\tau^{n/2}\exp\{-\frac\tau2(y-X\beta)'(y-X\beta)\}$ y la previa, $\pi(\beta,\tau)\propto\tau^{a_0-1}e^{-b_0\tau}\,\tau^{p/2}\exp\{-\frac\tau2(\beta-m_0)'V_0^{-1}(\beta-m_0)\}$. La posterior es proporcional al producto. Desarrolla la suma de las dos formas cuadráticas:

$$
(y-X\beta)'(y-X\beta)+(\beta-m_0)'V_0^{-1}(\beta-m_0)=\beta'(X'X+V_0^{-1})\beta-2\beta'(X'y+V_0^{-1}m_0)+y'y+m_0'V_0^{-1}m_0.
$$

Con $V_n^{-1}=X'X+V_0^{-1}$ y $m_n=V_n(X'y+V_0^{-1}m_0)$, los dos primeros términos son $\beta'V_n^{-1}\beta-2\beta'V_n^{-1}m_n=(\beta-m_n)'V_n^{-1}(\beta-m_n)-m_n'V_n^{-1}m_n$. Entonces la suma vale $(\beta-m_n)'V_n^{-1}(\beta-m_n)+2(b_n-b_0)$ con $b_n$ de [(8.3)](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#eq:bay08-ab), y

$$
\pi(\beta,\tau\mid y)\propto\tau^{a_0+n/2-1}e^{-b_n\tau}\cdot\tau^{p/2}\exp\left\{-\tfrac\tau2(\beta-m_n)'V_n^{-1}(\beta-m_n)\right\}.
$$

El segundo factor es, salvo la constante $(2\pi)^{-p/2}|V_n|^{-1/2}$, que no depende de los parámetros, la densidad $N_p(m_n,\tau^{-1}V_n)$ de $\beta$ dado $\tau$; el primero es el núcleo de $\text{Gamma}(a_n,b_n)$. Falta ver que $b_n>0$: $2(b_n-b_0)$ es el mínimo en $\beta$ de una suma de dos formas cuadráticas no negativas, así que $b_n\ge b_0>0$. $\blacksquare$

∎

Como $X'y=X'Xb$ cuando $X$ tiene rango completo, la media posterior es $m_n=(V_0^{-1}+X'X)^{-1}(V_0^{-1}m_0+X'X\,b)$: un **promedio de la media previa y de mínimos cuadrados ponderado por sus matrices de precisión**, la versión matricial del promedio ponderado del [cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html).

**Corolario 8.6** (la t de Student de los coeficientes). Integrando $\tau$, $\beta\mid y$ tiene distribución $t$ multivariante con $\nu=2a_n$ grados de libertad, posición $m_n$ y matriz de escala $(b_n/a_n)V_n$. En particular, cada coeficiente cumple $\beta_j\mid y\sim t_{2a_n}\!\left(m_{n,j},\ \sqrt{(b_n/a_n)\,[V_n]_{jj}}\right)$, y $E(\sigma^2\mid y)=b_n/(a_n-1)$.

**Demostración · [Corolario 8.6](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#bay08-tmarg).** Sea $Q=(\beta-m_n)'V_n^{-1}(\beta-m_n)$. La densidad marginal de $\beta$ es proporcional a $\int_0^\infty\tau^{a_n+p/2-1}e^{-\tau(b_n+Q/2)}\,d\tau=\Gamma(a_n+p/2)\,(b_n+Q/2)^{-(a_n+p/2)}$, es decir, a $\left(1+\frac{Q}{2b_n}\right)^{-(2a_n+p)/2}$. Con $\nu=2a_n$, $\frac{Q}{2b_n}=\frac1\nu(\beta-m_n)'\left[\tfrac{b_n}{a_n}V_n\right]^{-1}(\beta-m_n)$, y $(1+\frac1\nu(\beta-m)'S^{-1}(\beta-m))^{-(\nu+p)/2}$ es el núcleo de la $t$ multivariante con $\nu$ grados de libertad, posición $m$ y escala $S$. Sus marginales son $t$ univariantes con los mismos $\nu$ y la escala del elemento diagonal (la $t$ multivariante es una normal multivariante dividida por la misma raíz de una ji cuadrada, y las marginales de la normal son normales). La media de $\sigma^2=1/\tau$ con $\tau\sim\text{Gamma}(a_n,b_n)$ es $b_n/(a_n-1)$. $\blacksquare$

∎

**Ejemplo 8.7** (las 30 baterías con la previa del proveedor). Se completa la hoja con los ciclos: $m_0=(13;\ -0{,}05;\ -0{,}20)$, $V_0=\operatorname{diag}(4;\ 0{,}0016;\ 0{,}04)$, $a_0=3$, $b_0=0{,}5$. La marginal previa de $\beta_T$ es $t_6(-0{,}05;\ 0{,}0163)$, con 95 % entre $-0{,}0900$ y $-0{,}0100$. La suma de precisiones solo cambia la diagonal de $X'X$: $V_0^{-1}=\operatorname{diag}(0{,}25;\ 625;\ 25)$ se suma a $X'X$, cuya diagonal es $(30;\ 24\,277{,}33;\ 619{,}97)$. Resulta $a_n=18$, $b_n=3{,}3549$, $E(\sigma^2\mid y)=0{,}1973$ y

$$
m_n=(13{,}2522;\ -0{,}0515;\ -0{,}1631),
$$

con intervalos creíbles del 95 % ($t_{36;\,0{,}975}=2{,}0281$) de $(12{,}7334;\ 13{,}7710)$, $(-0{,}0680;\ -0{,}0350)$ y $(-0{,}2417;\ -0{,}0845)$. ¿Cuánto pesa el proveedor? La información de los datos sobre $\beta_T$, descontado lo que explican los otros coeficientes, es $1/[(X'X)^{-1}]_{TT}=2048$ (en unidades de $\tau$), y la previa aporta 625: como **unas 9 baterías** más. Para los ciclos, 25 contra 95,6: unas 8.

*Diagrama: **La actualización conjugada.** La previa normal-gamma y los datos resumidos en $X'X$, $X'y$, $y'y$ y $n$ entran a la cuenta de [(8.2)](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#eq:bay08-vm) y [(8.3)](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#eq:bay08-ab); salen la $t$ de los coeficientes, la gamma de la precisión y la $t$ predictiva.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#08-diagrama-2))

*Diagrama: **Previa, verosimilitud y posterior de la pendiente de la temperatura.** La previa del proveedor, ancha; la verosimilitud, centrada en $-0{,}0531$; la posterior, entre las dos y más angosta. La verdad, $-0{,}045$, en discontinua.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#08-diagrama-3))

*Diagrama: **Las elipses del 95 % en el plano de las dos pendientes.** La previa, con ejes paralelos; la de los datos, inclinada porque temperatura y ciclos tienen correlación 0,21; la posterior, dentro de ambas.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#08-diagrama-4))

¿Y si no hay proveedor? La **previa de referencia** (*reference prior*) del modelo lineal es $\pi(\beta,\tau)\propto1/\tau$: plana en $\beta$ y en $\log\sigma$. Es impropia, como las del [cap. 3](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html), y es el límite de la normal-gamma con $V_0^{-1}\to0$, $a_0=-p/2$ y $b_0=0$.

**Proposición 8.8** (con la previa de referencia, la posterior reproduce los números clásicos). Con $\pi(\beta,\tau)\propto1/\tau$ y $n>p$, $\beta\mid y\sim t_{n-p}\!\left(b,\ s^2(X'X)^{-1}\right)$ y $\tau\mid y\sim\text{Gamma}\!\left(\frac{n-p}2,\frac{\text{SCE}}2\right)$. El intervalo creíble de colas iguales de cada $\beta_j$ coincide numéricamente con el intervalo de confianza $t$ clásico.

**Demostración · [Proposición 8.8](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#bay08-ref).** Por la ortogonalidad del residuo de mínimos cuadrados, $\|y-X\beta\|^2=\text{SCE}+(\beta-b)'X'X(\beta-b)$. La posterior es $\pi(\beta,\tau\mid y)\propto\tau^{n/2-1}\exp\{-\frac\tau2[\text{SCE}+(\beta-b)'X'X(\beta-b)]\}$, que es $\text{NG}(b,(X'X)^{-1},\frac{n-p}2,\frac{\text{SCE}}2)$: el factor $\tau^{p/2}$ de la normal de $\beta$ sale de $\tau^{n/2-1}=\tau^{(n-p)/2-1}\tau^{p/2}$. Por el corolario [Corolario 8.6](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#bay08-tmarg), $\beta\mid y$ es $t$ con $2a_n=n-p$ grados de libertad y escala $(b_n/a_n)(X'X)^{-1}=\frac{\text{SCE}}{n-p}(X'X)^{-1}=s^2(X'X)^{-1}$. La posterior es propia si $n>p$, porque entonces $a_n>0$. El intervalo de colas iguales es $b_j\pm t_{n-p;\,0{,}975}\,s\sqrt{[(X'X)^{-1}]_{jj}}$, el mismo número que el clásico. $\blacksquare$

∎

La coincidencia es numérica, no de interpretación: el clásico dice que el procedimiento cubre el 95 % de las veces; el bayesiano, que dado lo observado hay probabilidad 0,95 de que $\beta_T$ esté adentro. Con la previa de referencia, $P(\beta_T>0\mid y)=7{,}7\cdot10^{-6}$, exactamente el valor p unilateral de la prueba $t$ de $H_0:\beta_T\ge0$, y $P(\beta_T<-0{,}045\mid y)=0{,}7848$; con la previa del proveedor, $0{,}7853$.

**Observación 8.9** (PyMC en Windows). En Windows sin compilador de C, PyTensor avisa que no encuentra `g++` y usa Python puro: el muestreo es más lento, pero con 4 cadenas de 1000 muestras tarda unos 5 a 10 segundos (más la compilación de la primera vez).

### Práctica (en la terminal): La misma regresión con statsmodels y con PyMC

Vas a ajustar el modelo de las 30 baterías por mínimos cuadrados y por muestreo con previas vagas. Trabaja en la carpeta `estadistica-bayesiana` del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html), con el entorno activado:

```
# Windows
cd $HOME\estadistica-bayesiana
.venv\Scripts\activate

# macOS y Linux
cd ~/estadistica-bayesiana
source .venv/bin/activate
```

1. Guarda este programa como `regresion_bayes.py` en esa carpeta.

```
"""La misma regresión de las 30 baterías con mínimos cuadrados (statsmodels) y con PyMC (previas vagas).

Uso: python regresion_bayes.py   (en la carpeta estadistica-bayesiana, junto a celdas.py)
"""
import time

import arviz as az
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pymc as pm
import statsmodels.formula.api as smf
from celdas import cargar

pd.set_option("display.width", 200)
pd.set_option("display.max_columns", 20)

d = cargar("regresion")
mco = smf.ols("horas ~ temperatura + ciclos", data=d).fit()
print(mco.params.round(4))
print(mco.conf_int().round(4))
print("s =", round(np.sqrt(mco.scale), 4))

with pm.Model() as modelo:
    b0 = pm.Normal("b0", 0, 100)                 # previas vagas: desviación enorme
    bT = pm.Normal("bT", 0, 100)
    bc = pm.Normal("bc", 0, 100)
    sigma = pm.HalfNormal("sigma", 10)
    mu = b0 + bT * d.temperatura.to_numpy() + bc * d.ciclos.to_numpy()
    pm.Normal("horas", mu, sigma, observed=d.horas.to_numpy())
    t0 = time.time()
    post = pm.sample(draws=1000, tune=1000, chains=4, cores=1, random_seed=2026, progressbar=False)
    print(f"muestreo: {time.time() - t0:.0f} s")

print(az.summary(post, ci_prob=0.95, round_to=4))
bT_s = post.posterior["bT"].to_numpy().ravel()
print("P(bT < -0,045 | y) =", round((bT_s < -0.045).mean(), 3))

# banda de rectas: autonomía contra temperatura con 4 cientos de ciclos
T = np.linspace(10, 45, 50)
s = az.extract(post, num_samples=200, random_seed=2026)
for b0_, bT_, bc_ in zip(s["b0"].values, s["bT"].values, s["bc"].values):
    plt.plot(T, b0_ + bT_ * T + bc_ * 4, color="tab:green", alpha=0.05)
plt.plot(T, mco.params["Intercept"] + mco.params["temperatura"] * T + mco.params["ciclos"] * 4, "k--",
         label="mínimos cuadrados")
plt.scatter(d.temperatura, d.horas, s=15, color="black")
plt.xlabel("temperatura (°C)")
plt.ylabel("autonomía (h), con 4 cientos de ciclos")
plt.legend()
plt.savefig("regresion_bayes.png", dpi=120)
plt.show()
```

2. Ejecútalo:

```
python regresion_bayes.py
```

**Qué observar:** statsmodels da $(13{,}2639;\ -0{,}0531;\ -0{,}1549)$ y los intervalos $(-0{,}0738;\ -0{,}0324)$ y $(-0{,}2509;\ -0{,}0589)$ para las pendientes. PyMC da medias posteriores $13{,}2678$, $-0{,}0529$ y $-0{,}1569$, iguales a mínimos cuadrados salvo el error de Monte Carlo (la columna `mcse_mean`, de 0,0003 para $\beta_T$), y R-hat de 1,0023 o menos. Los intervalos de colas iguales (`eti95`) son $(-0{,}0733;\ -0{,}0314)$ y $(-0{,}2534;\ -0{,}0579)$: casi los clásicos, pero no idénticos, porque las previas de PyMC no son exactamente $1/\tau$ y porque salen de 4000 muestras. La media posterior de $\sigma$, $0{,}4804$, supera a $s=0{,}4574$: la posterior de $\sigma$ tiene cola a la derecha. $P(\beta_T<-0{,}045\mid y)$ sale $0{,}774$, cerca del $0{,}7848$ exacto.

## La previa g de Zellner

Elegir $V_0$ en varias dimensiones es difícil: hay que decir cuánto se cree en cada coeficiente y cómo se correlacionan. Arnold Zellner propuso en 1986 una salida que solo pide un número.

**Definición 8.10** (previa g de Zellner). Sean $Z$ la matriz $n\times k$ de covariables **centradas** (cada columna menos su media) y el modelo $y=\alpha\mathbf 1+Z\beta+\varepsilon$. La **previa g** (*g-prior*) es

$$
\beta\mid\sigma^2\sim N_k\!\left(0,\ g\,\sigma^2(Z'Z)^{-1}\right),\qquad \pi(\alpha,\sigma^2)\propto1/\sigma^2,\tag{8.4}
$$

con $g>0$ fijo. Se escribe $\text{SCT}=\sum(y_i-\bar y)^2$ para la suma de cuadrados total (*total sum of squares*, SCT).

La matriz de la previa es la de la verosimilitud multiplicada por $g$: la previa tiene la forma de la información de los datos y vale $1/g$ de ella. Con $g=n$, la **previa de información unitaria** (*unit information prior*; Kass y Wasserman, 1995), la previa vale lo que una sola observación. Centrar las covariables hace que $\alpha$ y $\beta$ se separen: $\alpha\mid\sigma^2,y\sim N(\bar y,\sigma^2/n)$, independiente de $\beta$.

**Proposición 8.11** (el factor de contracción g/(1+g)). Con la previa g, si $b=(Z'Z)^{-1}Z'y$ es el estimador de mínimos cuadrados de las pendientes y $R^2$ el coeficiente de determinación,

$$
\begin{aligned}
\beta\mid\sigma^2,y&\sim N_k\!\left(\frac{g}{1+g}\,b,\ \frac{g}{1+g}\,\sigma^2(Z'Z)^{-1}\right),\\
\sigma^2\mid y&\sim\text{GI}\!\left(\frac{n-1}2,\ \frac{\text{SCT}}2\Bigl(1-\frac{g}{1+g}R^2\Bigr)\right),
\end{aligned}\tag{8.5}
$$

con SCT la suma de cuadrados total. La media posterior de las pendientes es la de mínimos cuadrados encogida hacia cero por $g/(1+g)$.

**Demostración · [Proposición 8.11](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#bay08-gcontr).** Como $Z'\mathbf 1=0$, $\|y-\alpha\mathbf 1-Z\beta\|^2=n(\bar y-\alpha)^2+\|y_c-Z\beta\|^2$ con $y_c=y-\bar y\mathbf 1$, y la integral en $\alpha$ deja un factor $\sigma\sqrt{2\pi/n}$. En $\beta$, dado $\sigma^2$, se multiplican $\exp\{-\frac1{2\sigma^2}\|y_c-Z\beta\|^2\}$ y $\exp\{-\frac1{2g\sigma^2}\beta'Z'Z\beta\}$. Es el [Teorema 8.5](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#bay08-post) con $V_0=g(Z'Z)^{-1}$ y $m_0=0$: $V_n^{-1}=Z'Z/g+Z'Z=\frac{1+g}{g}Z'Z$, así que $V_n=\frac g{1+g}(Z'Z)^{-1}$ y $m_n=V_nZ'y_c=\frac g{1+g}(Z'Z)^{-1}Z'y=\frac g{1+g}b$. El resto del exponente es $y_c'y_c-m_n'V_n^{-1}m_n=\text{SCT}-\frac g{1+g}b'Z'Zb$, y $b'Z'Zb=R^2\,\text{SCT}$ es la suma de cuadrados explicada. Las potencias de $\sigma^2$: $-\frac n2$ de la verosimilitud, $+\frac12$ de la integral de $\alpha$, $-\frac k2$ de la previa de $\beta$, $-1$ de $\pi(\sigma^2)$ y $+\frac k2$ al integrar $\beta$; suman $-\frac{n-1}2-1$, el exponente de una $\text{GI}(\frac{n-1}2,\cdot)$. $\blacksquare$

∎

**Ejemplo 8.12** (la previa g con las baterías). Con covariables centradas, las pendientes de mínimos cuadrados son las mismas, $-0{,}0531$ y $-0{,}1549$. Con $g=n=30$ el factor es $30/31=0{,}9677$ y las medias posteriores son $-0{,}0514$ y $-0{,}1499$; con $g=1$, la mitad: $-0{,}0265$ y $-0{,}0775$; con $g=1000$, prácticamente mínimos cuadrados. Con $g=30$, $E(\sigma^2\mid y)=\text{SCT}(1-0{,}9677\cdot0{,}6398)/27=0{,}2212$, con $\text{SCT}=15{,}6827$.

La previa g tiene otra virtud: su verosimilitud marginal sale en forma cerrada, y con ella los factores de Bayes del [cap. 6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html) entre submodelos.

**Proposición 8.13** (factor de Bayes con la previa g). Sea $M_\gamma$ el modelo con $k_\gamma$ de las covariables y coeficiente de determinación $R^2_\gamma$, y $M_0$ el modelo con solo el intercepto, todos con $\pi(\alpha,\sigma^2)\propto1/\sigma^2$. Entonces

$$
B_{\gamma0}=\frac{m_\gamma(y)}{m_0(y)}=(1+g)^{(n-1-k_\gamma)/2}\,\bigl[1+g(1-R^2_\gamma)\bigr]^{-(n-1)/2}.\tag{8.6}
$$

**Demostración · [Proposición 8.13](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#bay08-gbf).** Dado $\sigma^2$, e integrado $\beta$, el vector centrado $y_c$ es normal con media 0 y covarianza $\sigma^2(I+gP)$ en el espacio de dimensión $n-1$ ortogonal a $\mathbf 1$, donde $P=Z_\gamma(Z_\gamma'Z_\gamma)^{-1}Z_\gamma'$ es el proyector sobre las covariables. $P$ tiene $k_\gamma$ autovalores 1 y el resto 0, así que $\det(I+gP)=(1+g)^{k_\gamma}$ y $(I+gP)^{-1}=I-\frac g{1+g}P$, con lo que $y_c'(I+gP)^{-1}y_c=\text{SCT}(1-\frac g{1+g}R^2_\gamma)$. Integrar $\sigma^2$ con $1/\sigma^2$ da

$$
m_\gamma(y)=K\,(1+g)^{-k_\gamma/2}\Bigl[\text{SCT}\Bigl(1-\tfrac g{1+g}R^2_\gamma\Bigr)\Bigr]^{-(n-1)/2},
$$

con la misma constante $K$ en todos los modelos, porque $\alpha$ y $\sigma^2$ son comunes y tienen la misma previa (por eso la previa impropia no estorba). El modelo nulo es el caso $k=0$, $R^2=0$. Dividiendo, $(1+g)^{-k_\gamma/2}(1-\frac g{1+g}R^2_\gamma)^{-(n-1)/2}=(1+g)^{-k_\gamma/2}\bigl(\frac{1+g(1-R_\gamma^2)}{1+g}\bigr)^{-(n-1)/2}$, que es [(8.6)](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#eq:bay08-gbf). $\blacksquare$

∎

Con $g=30$: el modelo con solo la temperatura ($R^2=0{,}4935$) tiene $B=2204$ contra el nulo; solo ciclos ($R^2=0{,}2717$), $15$; los dos, $38\,725$. Con los cuatro modelos igual de probables antes, las probabilidades posteriores son $2{,}4\cdot10^{-5}$, $0{,}0538$, $0{,}0004$ y $0{,}9458$, y el factor de Bayes de «temperatura y ciclos» contra «solo temperatura» es $17{,}6$. Si $g$ es fijo, sin embargo, la previa g tiene problemas conocidos cuando $R^2$ se acerca a 1; las mezclas sobre $g$ (Liang y otros, 2008) los evitan.

*Diagrama: **La previa g encoge.** Las dos pendientes posteriores contra $g$ en escala logarítmica: de 0 a mínimos cuadrados, con el factor $g/(1+g)$ abajo y $g=n=30$ marcado.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#08-diagrama-6))

> **Laboratorio interactivo: Mueve g en la previa de Zellner y mira los coeficientes ir de cero a mínimos cuadrados**
>
> Mueve $\log_{10}g$ de $-1$ a 4. La primera gráfica dibuja las dos pendientes posteriores contra $\log g$ con el punto actual; la segunda, la recta posterior en 4 cientos de ciclos contra la de mínimos cuadrados. La lectura da el factor $g/(1+g)$, las pendientes, $E(\sigma^2\mid y)$, los factores de Bayes de [(8.6)](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#eq:bay08-gbf) y la probabilidad de los cuatro modelos. Busca el $g$ desde el cual «solo temperatura» deja de ser el favorito.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#08-lab-2

### La previa como datos ficticios

La previa g se puede leer como datos: $\beta\sim N(0,g\sigma^2(Z'Z)^{-1})$ es lo que diría la posterior de un experimento ficticio con el mismo diseño $Z$, respuestas iguales a la media y cada observación con peso $1/g$; es decir, $n/g$ observaciones ficticias. La idea vale para cualquier previa conjugada.

**Proposición 8.14** (la previa conjugada son datos ficticios). Sean $X_0$ ($n_0\times p$) e $y_0$ tales que $X_0'X_0=V_0^{-1}$ y $X_0'y_0=V_0^{-1}m_0$; existen siempre, por ejemplo con $X_0=L'$ e $y_0=L'm_0$, donde $V_0^{-1}=LL'$ es la factorización de Cholesky. Entonces la media posterior $m_n$ es el estimador de mínimos cuadrados con los datos aumentados $\binom{X}{X_0}$ y $\binom{y}{y_0}$.

**Demostración · [Proposición 8.14](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#bay08-ficticios).** Mínimos cuadrados con los datos aumentados es $(X'X+X_0'X_0)^{-1}(X'y+X_0'y_0)=(X'X+V_0^{-1})^{-1}(X'y+V_0^{-1}m_0)=m_n$ por [(8.2)](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#eq:bay08-vm). Con $X_0=L'$, $X_0'X_0=LL'=V_0^{-1}$ y $X_0'y_0=LL'm_0=V_0^{-1}m_0$. $\blacksquare$

∎

Con una variable, la hoja del proveedor se puede poner como $k$ baterías ficticias a 15 °C con 12,25 h y $k$ a 40 °C con 11 h, sobre la recta $13-0{,}05\,T$. Con $k=3$, $V_0^{-1}=3X_0'X_0=\begin{pmatrix}6&165\\165&5475\end{pmatrix}$, $m_0=(13;\ -0{,}05)$ y la media posterior es $12{,}7968-0{,}0568\,T$: entre la recta del proveedor y la de mínimos cuadrados, $12{,}8095-0{,}0601\,T$. La parte de la varianza también es ficticia: $\text{Gamma}(a_0,b_0)$ equivale a $2a_0$ observaciones que aportan una suma de cuadrados $2b_0$.

*Diagrama: **Seis baterías ficticias.** Las 30 reales, tres ficticias a 15 °C y tres a 40 °C sobre la recta del proveedor, la recta de mínimos cuadrados de las reales y la de todas juntas, que es la media posterior.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#08-diagrama-5))

> **Laboratorio interactivo: La previa como datos ficticios: mira la previa conjugada dibujada como puntos extra en la nube y cómo tiran de la recta al cambiar su peso**
>
> Mueve $k$, el número de baterías ficticias en cada uno de los dos puntos (de 0 a 40), y la altura de la recta del proveedor a 15 y a 40 °C. El tamaño de los círculos naranjas crece con $k$. La recta verde es mínimos cuadrados con los ficticios, que es la media posterior. La lectura traduce los ficticios a $m_0$ y $V_0^{-1}$. Con «Un proveedor optimista» (15 baterías por punto en una recta alta), mira cuánto arrastra la previa a la recta, y luego baja $k$.
>
> Las ficticias caen sobre la recta del proveedor: no agregan suma de cuadrados. La parte de la varianza de la previa (a₀, b₀) son otras 2a₀ observaciones ficticias que solo aportan su suma de cuadrados 2b₀.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#08-lab-3

## Predicción bayesiana: la predictiva posterior es una t de Student

Para predecir la autonomía de una batería nueva solo hacen falta $m_n$, $V_n$, $a_n$ y $b_n$. Antes de deducir la predictiva, la cuenta completa, paso a paso.

> **Laboratorio interactivo: Calculadora paso a paso: la precisión de la previa y X'X se suman, y cada matriz intermedia se muestra hasta llegar a la media posterior de los coeficientes**
>
> Con las 30 baterías y la previa del proveedor (o una vaga), «Siguiente paso» muestra en orden $V_0^{-1}$, $X'X$, su suma, la inversa $V_n$ por Gauss-Jordan, $V_0^{-1}m_0+X'y$, $m_n$ y, al final, $a_n$, $b_n$ y el intervalo de $\beta_T$. La matriz nueva sale con borde azul. El deslizador multiplica la precisión de la previa por $c$, de 0,01 a 100: mira cómo la diagonal de $V_n^{-1}$ casi no cambia hasta que $c\,V_0^{-1}$ se acerca a $X'X$, y cómo la gráfica de intervalos lleva la posterior de mínimos cuadrados a la previa.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#08-lab-4

**Teorema 8.15** (la predictiva posterior del modelo lineal). Para una batería nueva con regresores $\tilde x$ y respuesta $\tilde y=\tilde x'\beta+\tilde\varepsilon$, $\tilde\varepsilon\sim N(0,\tau^{-1})$ independiente de $y$, la predictiva posterior es

$$
\tilde y\mid y\sim t_{2a_n}\!\left(\tilde x'm_n,\ \sqrt{\tfrac{b_n}{a_n}\bigl(1+\tilde x'V_n\tilde x\bigr)}\right).\tag{8.7}
$$

La idea: dado $\tau$, $\tilde y$ es suma de dos normales independientes, la incertidumbre del coeficiente y el ruido nuevo; al promediar sobre la gamma de $\tau$, la normal se vuelve $t$.

**Demostración · [Teorema 8.15](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#bay08-pred).** Dado $\tau$ y $y$, $\tilde x'\beta\sim N(\tilde x'm_n,\tau^{-1}\tilde x'V_n\tilde x)$ por el [Teorema 8.5](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#bay08-post), y $\tilde\varepsilon\sim N(0,\tau^{-1})$ es independiente de $\beta$. Su suma es $\tilde y\mid\tau,y\sim N(\tilde x'm_n,\tau^{-1}h)$ con $h=1+\tilde x'V_n\tilde x$. Entonces

$$
p(\tilde y\mid y)=\int_0^\infty\sqrt{\tfrac{\tau}{2\pi h}}\,e^{-\tau(\tilde y-\tilde x'm_n)^2/(2h)}\,\frac{b_n^{a_n}}{\Gamma(a_n)}\tau^{a_n-1}e^{-b_n\tau}\,d\tau\propto\Bigl(b_n+\frac{(\tilde y-\tilde x'm_n)^2}{2h}\Bigr)^{-(a_n+1/2)}.
$$

Con $\nu=2a_n$ y $s^2=b_nh/a_n$, el último paréntesis es proporcional a $\bigl(1+\frac1\nu\frac{(\tilde y-\tilde x'm_n)^2}{s^2}\bigr)^{-(\nu+1)/2}$, el núcleo de $t_\nu(\tilde x'm_n,s)$. $\blacksquare$

∎

La escala tiene dos sumandos: $\frac{b_n}{a_n}\tilde x'V_n\tilde x$, lo que no se sabe de la recta, que se achica al crecer $n$; y $\frac{b_n}{a_n}$, el ruido de la batería nueva, que no se achica nunca. Lejos del centro de los datos, $\tilde x'V_n\tilde x$ crece y la banda se abre como una trompeta.

**Ejemplo 8.16** (una batería a 30 °C con 4 cientos de ciclos). Con $\tilde x=(1;\ 30;\ 4)$ y la previa del proveedor, $\tilde y\mid y\sim t_{36}(11{,}0551;\ 0{,}4396)$ y el intervalo predictivo del 95 % es $(10{,}1636;\ 11{,}9467)$. Con la previa de referencia, $t_{27}(11{,}0514;\ 0{,}4660)$ e intervalo $(10{,}0952;\ 12{,}0075)$: el intervalo de predicción clásico, número por número. El atajo de «enchufar» $b$ y $s$ en una normal, $11{,}0514\pm1{,}96\cdot0{,}4574=(10{,}1549;\ 11{,}9479)$, es más angosto que el de referencia porque ignora la incertidumbre de los coeficientes y de $\sigma$. La media de las baterías así, no una sola, va de $10{,}8685$ a $11{,}2343$.

*Diagrama: **La banda de la media y la banda predictiva.** Con la previa de referencia y 4 cientos de ciclos: la banda angosta de $\tilde x'\beta$, que se abre en los extremos, y la ancha de $\tilde y$, la $t_{27}$, que no baja del ruido.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#08-diagrama-7))

## Selección y validación del modelo por simulación y remuestreo

Un modelo bayesiano se revisa con dos preguntas distintas: ¿el código calcula bien la posterior que dice calcular?, y ¿el modelo predice bien datos que no vio? La primera se contesta simulando; la segunda, dejando datos afuera.

**Validación por simulación.** Si se saca $\tilde\theta$ de la previa, se simulan datos $\tilde y$ con él y se calcula la posterior, el $\tilde\theta$ verdadero debe parecer una muestra más de esa posterior. Cook, Gelman y Rubin (2006) lo usaron para encontrar errores de programación, y Talts y otros (2018) lo convirtieron en la **calibración basada en simulación** (*simulation-based calibration*, SBC).

**Proposición 8.17** (el rango del parámetro verdadero es uniforme). Sean $\tilde\theta\sim\pi$, $\tilde y\mid\tilde\theta\sim p(y\mid\tilde\theta)$ y, dado $\tilde y$, $\theta^{(1)},\dots,\theta^{(L)}$ independientes de $\pi(\theta\mid\tilde y)$, con $\theta$ real y distribución continua. Entonces el rango $r=\#\{l:\theta^{(l)}<\tilde\theta\}$ es uniforme en $\{0,1,\dots,L\}$.

**Demostración · [Proposición 8.17](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#bay08-sbc).** La densidad conjunta de $(\tilde\theta,\theta^{(1)},\dots,\theta^{(L)})$ es $\int\pi(\tilde\theta)p(\tilde y\mid\tilde\theta)\prod_l\pi(\theta^{(l)}\mid\tilde y)\,d\tilde y$. Por el teorema de Bayes, $\pi(\tilde\theta)p(\tilde y\mid\tilde\theta)=m(\tilde y)\pi(\tilde\theta\mid\tilde y)$, así que la conjunta es $\int m(\tilde y)\,\pi(\tilde\theta\mid\tilde y)\prod_l\pi(\theta^{(l)}\mid\tilde y)\,d\tilde y$, simétrica en sus $L+1$ argumentos: los $L+1$ valores son intercambiables. Como no hay empates (con probabilidad 1), cada uno de ellos tiene la misma probabilidad, $1/(L+1)$, de ser el $(r+1)$-ésimo menor, para cada $r$. $\blacksquare$

∎

Con la previa del proveedor, 1000 repeticiones (semilla 2026) y $L=99$, los rangos de $\beta_T$ agrupados en diez casillas dan 100, 93, 100, 113, 96, 98, 108, 89, 97 y 106: la prueba ji cuadrada de uniformidad da $\chi^2=4{,}68$ con $p=0{,}86$. Si se introduce a propósito un error, ajustar con una previa diez veces más angosta que la de la simulación, las casillas extremas reciben 271 y 314: la posterior calculada es demasiado angosta y el valor verdadero cae seguido fuera de ella. En las mismas 1000 simulaciones, el intervalo del 95 % cubrió el $\beta_T$ verdadero 954 veces. Esa es una cobertura **promediada sobre la previa**; en el valor verdadero fijo $(13{,}2;\ -0{,}045;\ -0{,}18)$ con $\sigma=0{,}45$, 1000 conjuntos simulados dan 0,967 con la previa del proveedor y 0,946 con la de referencia.

*Diagrama: **La calibración basada en simulación.** El ciclo previa → datos → posterior → 99 muestras → rango, repetido mil veces; abajo, el histograma plano de un código correcto y el de un código con la previa equivocada, con forma de U.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#08-diagrama-9))

**Validación por remuestreo.** Para comparar modelos por cómo predicen, se deja fuera cada batería, se ajusta con las otras 29 y se evalúa la densidad predictiva [(8.7)](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#eq:bay08-pred) en la batería que faltó. La suma de los logaritmos es la **densidad predictiva logarítmica esperada dejando uno fuera** (*expected log predictive density, leave-one-out*, elpd LOO), que el [cap. 6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html) aproxima con muestras; aquí, con previas conjugadas, sale exacta. Con la previa de referencia: modelo nulo $-34{,}91$, solo temperatura $-25{,}91$, solo ciclos $-31{,}22$ y temperatura y ciclos $-22{,}04$. El factor de Bayes y la validación cruzada eligen lo mismo, aunque miden cosas distintas: el primero, qué tan bien predijo cada modelo los datos uno tras otro desde la previa; la segunda, qué tan bien predice cada dato desde los demás. El *bootstrap* de [Inferencia, cap. 12](https://aaramirez.github.io/mate-inferencia/12-remuestreo.html) y la validación en $K$ bloques son las otras formas de remuestrear.

*Diagrama: **Dos criterios, el mismo ganador.** La probabilidad posterior de los cuatro modelos con la previa g y el elpd LOO exacto: los dos prefieren temperatura y ciclos.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#08-diagrama-8))

> **Laboratorio interactivo: Lado a lado: mínimos cuadrados y posterior con previa informativa para n = 5 y para n = 500**
>
> El laboratorio simula, con semilla, baterías de la recta verdadera $13{,}2-0{,}045\,T-0{,}18\,c$ con $\sigma=0{,}45$: un conjunto chico ($n$ de 4 a 20, 5 al empezar) y uno de 500. Para cada uno dibuja tres intervalos del 95 % de $\beta_T$: la previa, mínimos cuadrados y la posterior, con la verdad en discontinua. Cambia la semilla varias veces con $n=5$ y mira cuánto salta mínimos cuadrados y cuánto la posterior. Luego elige la previa equivocada, centrada en $-0{,}10$: con $n=5$ engaña, con $n=500$ casi no importa.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#08-lab-5

*Diagrama: **El flujo de trabajo bayesiano de una regresión.** Modelo, previa, comprobación predictiva previa, ajuste, diagnóstico, comprobación predictiva posterior y validación, decisión; con los regresos a la previa o al modelo cuando algo falla.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#08-diagrama-10))

> **En la práctica.** **Regresión bayesiana en producción.** En Python, PyMC y Bambi (que escribe `bmb.Model("horas ~ temperatura + ciclos", d)` con fórmulas como las de R) ajustan este modelo con previas a elección; en R, `brms` y `rstanarm` lo hacen sobre Stan. `BayesianRidge` de scikit-learn es la regresión con previa normal sobre los coeficientes y gamma sobre las precisiones, cuyos hiperparámetros se eligen maximizando la evidencia. La actualización conjugada de [(8.2)](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#eq:bay08-vm) es la base de los **mínimos cuadrados recursivos**, que agregan una observación a la vez sin invertir matrices grandes: así ajustan en línea su modelo los sistemas de gestión de baterías (BMS, *battery management system*) que estiman la resistencia interna y la capacidad a medida que la batería envejece, un caso particular del filtro de Kalman del [cap. 12](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html). La previa g y sus mezclas están en el paquete `BAS` de R para seleccionar variables, y la calibración basada en simulación, en el paquete `SBC` de R y en los flujos de trabajo de Stan.

## Ejercicios

**Ejercicio 8.1** ★☆☆. Con la previa de referencia, $b_T=-0{,}0531$, error estándar $0{,}0101$ y $n-p=27$. Escribe la posterior de $\beta_T$ y su intervalo creíble del 95 %.

**Pista.** Usa la [Proposición 8.8](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#bay08-ref) y $t_{27;\,0{,}975}=2{,}0518$.

**Solución.** $\beta_T\mid y\sim t_{27}(-0{,}0531;\ 0{,}0101)$; el intervalo es $-0{,}0531\pm2{,}0518\cdot0{,}0101=(-0{,}0738;\ -0{,}0324)$, el mismo que el de confianza.

**Ejercicio 8.2** ★☆☆. Con la previa g, ¿qué factor de contracción corresponde a $g=1$, $g=9$ y $g=n=30$? ¿Cuál es la media posterior de $\beta_c$ en cada caso, si mínimos cuadrados da $-0{,}1549$?

**Pista.** El factor es $g/(1+g)$.

**Solución.** $0{,}5$, $0{,}9$ y $0{,}9677$; las medias, $-0{,}0775$, $-0{,}1394$ y $-0{,}1499$.

**Ejercicio 8.3** ★☆☆. Con la previa de referencia, la predicción a 45 °C y 8 cientos de ciclos es $9{,}6352$ con escala predictiva $0{,}5171$. Calcula el intervalo predictivo del 95 %.

**Pista.** Es una $t_{27}$: multiplica la escala por $2{,}0518$.

**Solución.** $9{,}6352\pm2{,}0518\cdot0{,}5171=9{,}6352\pm1{,}0610=(8{,}5742;\ 10{,}6962)$. Es más ancho que el de 30 °C y 4 cientos, $(10{,}0952;\ 12{,}0075)$, porque el punto está en la esquina de los datos.

**Ejercicio 8.4** ★★☆. Con una sola variable sin intercepto, $y_i=\beta x_i+\varepsilon_i$, y previa $\beta\mid\tau\sim N(m_0,\tau^{-1}v_0)$, demuestra que $m_n$ es un promedio ponderado de $m_0$ y de $b=\sum x_iy_i/\sum x_i^2$, y di los pesos.

**Pista.** Especializa [(8.2)](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#eq:bay08-vm) con $p=1$.

**Solución.** $V_n=1/(1/v_0+\sum x_i^2)$ y $m_n=V_n(m_0/v_0+\sum x_iy_i)=V_n(m_0/v_0+b\sum x_i^2)$. Los pesos son $w_0=(1/v_0)/(1/v_0+\sum x_i^2)$ para $m_0$ y $1-w_0$ para $b$: las precisiones relativas de la previa y de los datos.

**Ejercicio 8.5** ★★☆. Ponle a la hoja del proveedor, con una variable, $k=3$ baterías ficticias a 15 °C (12,25 h) y 3 a 40 °C (11 h). Calcula $V_0^{-1}=X_0'X_0$ y verifica que $V_0^{-1}m_0=X_0'y_0$ da $m_0=(13;\ -0{,}05)$.

**Pista.** $X_0$ tiene tres filas $(1;\ 15)$ y tres $(1;\ 40)$.

**Solución.** $X_0'X_0=\begin{pmatrix}6&165\\165&3(225)+3(1600)\end{pmatrix}=\begin{pmatrix}6&165\\165&5475\end{pmatrix}$ y $X_0'y_0=(3\cdot12{,}25+3\cdot11;\ 3\cdot15\cdot12{,}25+3\cdot40\cdot11)=(69{,}75;\ 1871{,}25)$. Resolviendo, $6m_1+165m_2=69{,}75$ y $165m_1+5475m_2=1871{,}25$ dan $m_2=-0{,}05$ y $m_1=13$.

**Ejercicio 8.6** ★★☆. Demuestra que, con la previa de referencia, $P(\beta_j>0\mid y)$ es igual al valor p de la prueba $t$ unilateral de $H_0:\beta_j\ge0$ contra $H_1:\beta_j<0$. Compruébalo con $\beta_T$, cuyo estadístico es $t=-5{,}2526$ con 27 grados de libertad.

**Pista.** $P(\beta_j>0\mid y)=P\bigl(T_{27}>-b_j/\text{ee}_j\bigr)$ con $T_{27}$ una $t$ estándar, y la $t$ es simétrica.

**Solución.** $P(\beta_j>0\mid y)=P(b_j+\text{ee}_jT>0)=P(T>-b_j/\text{ee}_j)=P(T<b_j/\text{ee}_j)$, que es el valor p unilateral izquierdo con $t=b_j/\text{ee}_j$. Con $t=-5{,}2526$, $P(T_{27}<-5{,}2526)=7{,}7\cdot10^{-6}$.

**Ejercicio 8.7** ★★★. Con la previa g, deduce $E(\sigma^2\mid y)=\text{SCT}\bigl(1-\frac g{1+g}R^2\bigr)/(n-3)$ y calcúlala con $g=30$, $\text{SCT}=15{,}6827$, $R^2=0{,}6398$ y $n=30$.

**Pista.** La media de $\text{GI}(\alpha,\beta)$ es $\beta/(\alpha-1)$; usa [(8.5)](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#eq:bay08-gpost).

**Solución.** Con $\alpha=(n-1)/2$ y $\beta=\frac{\text{SCT}}2(1-\frac g{1+g}R^2)$, $E(\sigma^2\mid y)=\frac{\text{SCT}(1-\frac g{1+g}R^2)/2}{(n-1)/2-1}=\frac{\text{SCT}(1-\frac g{1+g}R^2)}{n-3}$. Numéricamente, $15{,}6827(1-0{,}9677\cdot0{,}6398)/27=15{,}6827\cdot0{,}3809/27=0{,}2212$.

**Ejercicio 8.8** ★★★. Demuestra que, con la previa de referencia, el intervalo predictivo del 95 % de [(8.7)](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#eq:bay08-pred) coincide con el intervalo de predicción clásico $\tilde x'b\pm t_{n-p;\,0{,}975}\,s\sqrt{1+\tilde x'(X'X)^{-1}\tilde x}$.

**Pista.** En la [Proposición 8.8](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#bay08-ref), $m_n=b$, $V_n=(X'X)^{-1}$, $a_n=(n-p)/2$ y $b_n=\text{SCE}/2$.

**Solución.** $2a_n=n-p$ y $\frac{b_n}{a_n}=\frac{\text{SCE}}{n-p}=s^2$, así que [(8.7)](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#eq:bay08-pred) es $t_{n-p}\bigl(\tilde x'b,\ s\sqrt{1+\tilde x'(X'X)^{-1}\tilde x}\bigr)$; sus cuantiles 2,5 % y 97,5 % son los extremos del intervalo clásico.

**Ejercicio 8.9** ★★★. En la calibración basada en simulación, explica qué forma tendría el histograma de rangos si la posterior calculada estuviera **corrida** hacia valores altos de $\beta_T$ (por ejemplo, por un signo mal puesto en $m_0$), y por qué.

**Pista.** Si la posterior calculada está a la derecha de la correcta, ¿cuántas de las 99 muestras quedan por debajo del valor verdadero?

**Solución.** Pocas: el rango $r=\#\{\theta^{(l)}<\tilde\theta\}$ sale chico con frecuencia y el histograma se amontona a la izquierda (decreciente). Una posterior demasiado angosta da forma de U; una demasiado ancha, forma de joroba en el centro; una corrida, una pendiente.

## Con la IA

### Prompt para la IA: Mi previa en datos ficticios

```
Te voy a dar mi previa normal-gamma para una regresión ($m_0$, $V_0$, $a_0$, $b_0$) y el tamaño de mi muestra. Tradúcela a datos ficticios: cuántas observaciones equivalentes aporta para cada coeficiente, en qué puntos del diseño quedarían y cuánta suma de cuadrados agrega a la varianza. Dime si mi previa pesa más que los datos en algún coeficiente.
```

### Prompt para la IA: Revisa mi deducción de la predictiva t

```
Te paso mi deducción de que la predictiva posterior del modelo lineal conjugado es una t con $2a_n$ grados de libertad y escala $\sqrt{(b_n/a_n)(1+\tilde x'V_n\tilde x)}$. Revisa la parte en que integro la precisión y señálame el primer error sin escribir la deducción completa.
```

## La idea clave

El modelo lineal con previa normal-gamma es conjugado: la posterior suma las precisiones de la previa y de los datos, $V_n^{-1}=V_0^{-1}+X'X$, y su media es un promedio de la previa y de mínimos cuadrados ponderado por esas precisiones. Al integrar la varianza, los coeficientes y la predicción de una batería nueva son $t$ de Student. Con la previa de referencia, los números son los clásicos; con la del proveedor, la pendiente pasa de $-0{,}0531$ a $-0{,}0515$ y el intervalo se angosta, porque la hoja técnica vale como nueve baterías. La previa g pide un solo número y encoge por $g/(1+g)$; da factores de Bayes cerrados, que eligen temperatura y ciclos, igual que la validación cruzada. La calibración por simulación comprueba que el cálculo es correcto. **Con previas conjugadas, la regresión bayesiana es mínimos cuadrados con datos ficticios añadidos por la previa.**

## Pruébate

### Pruébate

- **¿Por qué se trabaja con la precisión $\tau=1/\sigma^2$?**
  Respuesta: Porque las precisiones se suman: $V_n^{-1}=V_0^{-1}+X'X$, y la gamma sobre $\tau$ es conjugada.
- **¿Qué distribución tiene un coeficiente después de integrar la varianza?**
  Respuesta: Una $t$ con $2a_n$ grados de libertad, posición $m_{n,j}$ y escala $\sqrt{(b_n/a_n)[V_n]_{jj}}$.
- **¿Con qué previa coinciden los intervalos creíbles con los de confianza clásicos?**
  Respuesta: Con la de referencia, $\pi(\beta,\tau)\propto1/\tau$.
- **¿Qué hace el factor $g/(1+g)$?**
  Respuesta: Encoge hacia cero las pendientes de mínimos cuadrados; con $g=n$, la previa vale una observación.
- **¿Por qué la banda predictiva no se angosta hasta cero aunque $n$ crezca?**
  Respuesta: Porque incluye el ruido de la batería nueva, $b_n/a_n$, que estima $\sigma^2$ y no baja con $n$.
- **¿Qué forma tiene el histograma de la calibración basada en simulación si todo está bien?**
  Respuesta: Plano: el rango del parámetro verdadero es uniforme.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es la «paradoja de la información» de la previa g con $g$ fijo y por qué la evitan las mezclas de previas g?
   Pista: busca «information paradox g-prior Liang Paulo Molina Clyde Berger».
2. ¿Qué es el *bootstrap* bayesiano de Rubin y en qué se diferencia del de Efron?
   Pista: busca «Bayesian bootstrap Rubin 1981 Dirichlet weights».
3. ¿Cómo se extiende la normal-gamma a una regresión con varias respuestas a la vez?
   Pista: busca «matrix normal inverse Wishart multivariate regression conjugate».
4. ¿Qué es un factor de olvido en los mínimos cuadrados recursivos y para qué sirve en un sistema que envejece?
   Pista: busca «recursive least squares forgetting factor battery».
5. ¿Qué es la previa de Zellner y Siow y qué distribución pone sobre los coeficientes?
   Pista: busca «Zellner Siow prior Cauchy».

## Para saber más

### Para saber más

- [Bayesian linear regression](https://en.wikipedia.org/wiki/Bayesian_linear_regression) · la regresión conjugada y sus fórmulas, en inglés
- [g-prior](https://en.wikipedia.org/wiki/G-prior) · la previa de Zellner, en inglés
- [Validating Bayesian inference algorithms with simulation-based calibration](https://arxiv.org/abs/1804.06788) · el artículo de Talts, Betancourt, Simpson, Vehtari y Gelman, en inglés
- [BAS](https://merliseclyde.github.io/BAS/) · el paquete de R de Merlise Clyde para seleccionar variables con previas g y sus mezclas, en inglés
- [SBC](https://hyunjimoon.github.io/SBC/) · el paquete de R para la calibración basada en simulación, en inglés
- [Linear regression in PyMC](https://www.pymc.io/projects/docs/en/stable/learn/core_notebooks/GLM_linear.html) · el modelo lineal en PyMC, en inglés
- [Bambi](https://bambinos.github.io/bambi/) · modelos bayesianos con fórmulas en Python, en inglés
- [BayesianRidge (scikit-learn)](https://scikit-learn.org/stable/modules/linear_model.html#bayesian-ridge-regression) · la regresión bayesiana con evidencia maximizada, en inglés
