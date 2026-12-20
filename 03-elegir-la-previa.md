---
titulo: "Elegir la previa: informativas, no informativas y de referencia"
curso: "Estadística bayesiana"
posicion: "Capítulo 03 de 13"
url: https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
---

# Elegir la previa: informativas, no informativas y de referencia

*Un ingeniero de la fábrica dice: «lo típico es 3 % de celdas defectuosas, y casi seguro está entre 1 % y 6 %». Esa frase cabe en una Beta(3,684; 116,65). Otro analista prefiere «no suponer nada» y usa la uniforme, que en la escala del logaritmo de las odds deja de ser plana. Este capítulo enseña a traducir la opinión de un experto en parámetros, a construir la previa de Jeffreys, que no depende de cómo se escriba el parámetro, a reconocer cuándo una previa impropia da una posterior que no existe, a usar previas débilmente informativas revisadas con su predictiva y a medir cuánto cambia la conclusión si se cambia la previa: con 12 defectuosas en 300, la regla de alarma de la fábrica se dispara con dos de cinco previas razonables.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html.

El material de Matemática está en proceso de curado: puede tener errores.

El [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html) puso la previa en la fórmula y el [cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html) mostró que, si es conjugada, actualizar es sumar. Falta la pregunta incómoda: **¿de dónde sale la previa?** Este capítulo da cuatro respuestas, de la más informativa a la menos, y una regla que vale para todas: la previa se declara, se justifica y se pone a prueba.

## Previas informativas: elicitar a un experto y traducirlo a parámetros

> **Imagínalo así.** Antes de cotizar una reparación, un mecánico con veinte años de oficio dice: «este repuesto dura unos tres años; casi nunca menos de uno ni más de seis». No tiene una base de datos, pero sabe mucho. Tirar esa frase a la basura para «ser objetivos» es desperdiciar información; creerla sin preguntar es otra forma de error. Lo sensato es escribirla como una distribución, ver qué predice y compararla con los datos cuando lleguen.

**Observación 3.1** (La fábrica). Celdas Ejemplo, la fábrica ficticia de celdas de ion de litio de Inferencia estadística, probó seis lotes de 50 celdas con 2, 1, 3, 1, 2 y 3 defectuosas: 12 de 300. Su previa de trabajo es $\text{Beta}(3,97)$, «la experiencia dice 3 %, con el peso de 100 celdas», que da la posterior $\text{Beta}(15,385)$ ([cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html)). Las 60 fallas diarias de la línea suman 127 ([cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html)). Los datos son ficticios y salen de `celdas.py` con semilla 2026.

**Definición 3.2** (elicitación). **Elicitar** una previa (*prior elicitation*) es obtener de una o varias personas que conocen el problema afirmaciones sobre cantidades observables o interpretables (un valor típico, un rango plausible, la probabilidad de superar un umbral) y elegir una distribución $\pi(\theta)$ de una familia dada cuyas características coincidan con esas afirmaciones.

Hay tres traducciones comunes para una proporción $p$ con previa $\text{Beta}(a,b)$, de media $a/(a+b)$:

1. **Pseudo-observaciones.** «3 %, con el peso de 100 celdas» es $a+b=100$ y $a/(a+b)=0{,}03$: la $\text{Beta}(3,97)$ de la fábrica. Es la lectura del [cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html): la previa vale como 3 defectuosas en 100 celdas ya vistas.
2. **Momentos.** Si el experto da una media $m$ y una desviación típica $s$, se resuelve $m=a/(a+b)$ y $s^2=m(1-m)/(a+b+1)$. Con $m=0{,}03$ y $s=0{,}0125$ sale $a+b=m(1-m)/s^2-1=185{,}2$ y $\text{Beta}(5{,}557;\,179{,}68)$.
3. **Cuantiles.** Las personas responden mejor a «¿entre qué valores está, casi seguro?» que a «¿cuál es la desviación típica?». Se buscan $a$ y $b$ tales que los cuantiles de la beta coincidan con los extremos del rango.

**Ejemplo 3.3** (típico 3 %, casi seguro entre 1 % y 6 %). Un ingeniero de la línea dice: «lo típico es 3 %; casi seguro (90 %) está entre 1 % y 6 %». Se buscan $a,b$ con $F_{a,b}(0{,}01)=0{,}05$ y $F_{a,b}(0{,}06)=0{,}95$, donde $F_{a,b}$ es la función de distribución de la beta. No hay fórmula cerrada: se minimiza la distancia entre los cuantiles pedidos y los de la beta, por ejemplo con Nelder-Mead sobre $(\log a,\log b)$, y sale

$$
\pi(p)=\text{Beta}(3{,}684;\ 116{,}65),\qquad\text{media }0{,}0306,\quad\text{mediana }0{,}0280,\quad\text{moda }0{,}0227 .
$$

Su peso, $a+b=120{,}3$, es parecido al de la previa de la fábrica, y deja exactamente 0,90 entre 1 % y 6 % (la $\text{Beta}(3,97)$ deja 0,86). El valor típico, 3 %, no entró en el ajuste: sirve de **comprobación**. Cae en el cuantil 0,55 de la beta elicitada, cerca de la mediana, así que la opinión es coherente. Si hubiera caído en el cuantil 0,9, el rango y el típico contarían historias distintas y habría que volver a preguntar.

Dos de tres datos se usan para ajustar y el tercero para comprobar: es la regla general de la elicitación, que siempre pide **más afirmaciones que parámetros**. Los protocolos formales, como SHELF (*Sheffield Elicitation Framework*, marco de elicitación de Sheffield), agregan otras dos: preguntar a varias personas por separado y luego discutir, y mostrarles las consecuencias de su previa, por ejemplo cuántas defectuosas predice para el próximo lote, para que la corrijan.

*Diagrama: **La previa elicitada.** La Beta(3,684; 116,65) con el 90 % sombreado entre 1 % y 6 %, los cuantiles 0,05 y 0,95 marcados y el valor típico 3 % en una línea punteada, que cae en su cuantil 0,55. Con línea discontinua, la Beta(3, 97) de la fábrica, casi igual.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#03-diagrama-2))

> **Laboratorio interactivo: Elicitación: da un valor típico y un rango plausible para la tasa de falla y mira la beta que traduce tu opinión, con sus cuantiles marcados**
>
> Mueve el valor típico, los dos extremos del rango y lo que significa «casi seguro» (de 50 % a 98 %). El laboratorio ajusta la beta cuyos cuantiles coinciden con el rango (Nelder-Mead sobre los logaritmos de $a$ y $b$) y la dibuja con el rango sombreado; la lectura da la beta, su media, mediana y moda, su peso $a+b$, la probabilidad de un lote de 50 sin defectuosas y en qué cuantil cae tu valor típico. Prueba «típico 2 %, entre 1 % y 10 %» y mira la advertencia.
>
> La beta se ajusta con los dos extremos del rango, que se vuelven sus cuantiles (con 90 %, el 5 % y el 95 %). El valor típico no entra en el ajuste: sirve para comprobar que tu opinión es coherente. Si queda lejos de la mediana, revisa el rango o el típico.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#03-lab-3

*Diagrama: **Cómo elegir la previa.** Si hay conocimiento previo confiable, se elicita, se traduce a parámetros y se revisa con la previa predictiva, volviendo a elicitar si predice datos absurdos. Si no lo hay, una previa de referencia (Jeffreys) cuando se necesita invariancia, o una débilmente informativa. Con una impropia, se comprueba que la posterior sea propia. Todos los caminos terminan en el análisis de sensibilidad y en declarar la previa en el informe.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#03-diagrama-1))

## La previa uniforme y su falta de invariancia ante reparametrizaciones

Cuando no se sabe nada, la tentación es repartir la probabilidad por igual: el **principio de razón insuficiente** (*principle of insufficient reason*) de Bayes y de Laplace, que para $p$ da la $\text{Beta}(1,1)$. El problema es que «por igual» depende de cómo se escriba el parámetro.

**Proposición 3.4** (cambio de variable de una previa). Sea $\theta$ con densidad previa $\pi_\theta$ y $\varphi=h(\theta)$ con $h$ estrictamente monótona y derivable, de inversa $g$. Entonces $\varphi$ tiene densidad

$$
\pi_\varphi(\varphi)=\pi_\theta\bigl(g(\varphi)\bigr)\,\bigl|g'(\varphi)\bigr| .\tag{3.1}
$$

**Demostración · [Proposición 3.4](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#bay03-cambio).** Si $h$ es creciente, $P(\varphi\le c)=P(\theta\le g(c))=\int_{-\infty}^{g(c)}\pi_\theta(t)\,dt$, y derivando en $c$ con la regla de la cadena queda $\pi_\theta(g(c))\,g'(c)$. Si es decreciente, $P(\varphi\le c)=P(\theta\ge g(c))$ y la derivada es $-\pi_\theta(g(c))\,g'(c)$, positiva porque $g'<0$. En los dos casos es [(3.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#eq:bay03-cambio). $\blacksquare$

∎

**Ejemplo 3.5** (la uniforme en p, vista en log-odds). Sea $\varphi=\log\frac{p}{1-p}$, el logaritmo de la razón de odds o **logit** (*log-odds*), la escala natural de la regresión logística. Su inversa es $p=g(\varphi)=1/(1+e^{-\varphi})$, con $g'(\varphi)=p(1-p)$. Si $p\sim U(0,1)$, por [(3.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#eq:bay03-cambio)

$$
\pi_\varphi(\varphi)=\frac{e^{\varphi}}{(1+e^{\varphi})^2},
$$

la densidad logística: un pico en $\varphi=0$, con 0,46 de probabilidad entre $-1$ y $1$. Al revés, si se pone una uniforme en $\varphi$ entre $-L$ y $L$, la densidad de $p$ es $\frac{1}{2L}\cdot\frac{1}{p(1-p)}$ en $[g(-L),g(L)]$, que se amontona cerca de 0 y de 1: con $L=5$ deja 0,08 de la probabilidad fuera de $(0{,}01;\,0{,}99)$ y con $L=10$, 0,54. Cuando $L\to\infty$, la uniforme en $\varphi$ tiende a la previa impropia $\pi(p)\propto 1/(p(1-p))$, la $\text{Beta}(0,0)$ de la última sección.

La conclusión es incómoda: «no sé nada sobre $p$» y «no sé nada sobre el logit de $p$» son previas distintas, y no hay una sola manera de no saber. Hacía falta una regla que diera **la misma** previa en cualquier escala.

*Diagrama: **La previa uniforme deformada por un cambio de variable.** Arriba, la uniforme en p vista en la escala del logit: se vuelve la logística, con 0,46 de probabilidad entre −1 y 1. Abajo, la uniforme en φ entre −5 y 5 vista en la escala de p: se amontona en 0 y en 1.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#03-diagrama-3))

> **Laboratorio interactivo: Uniforme en p frente a uniforme en log-odds: transforma la previa y mira que deja de ser plana**
>
> Elige la previa de partida (uniforme en $p$, uniforme en $\varphi$ entre $-L$ y $L$, Jeffreys o la de la fábrica) y mira 4000 muestras con semilla dibujadas en las dos escalas, cada una con su densidad exacta. La lectura cuenta qué fracción cae cerca de 0 o de 1 en $p$ y entre $-1$ y $1$ en $\varphi$. Lleva $L$ a 12: ¿cuánto queda de «no sé nada»?
>
> Arriba, la previa en la escala de p; abajo, la misma previa en la escala de φ = log(p/(1−p)). Las 4000 muestras son las mismas: cada una se dibuja en las dos escalas. Lleva L a 12 y mira dónde quedan las muestras en la escala de p.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#03-lab-1

## La previa de Jeffreys: invariancia a partir de la información de Fisher (demostración)

Harold Jeffreys (1946) encontró una regla invariante usando una cantidad que ya se transforma bien: la **información de Fisher** (*Fisher information*), $I(\theta)=-E_\theta\bigl[\partial^2_\theta\log p(Y\mid\theta)\bigr]$, que se estudió en [Inferencia estadística](https://aaramirez.github.io/mate-inferencia/03-metodos-de-estimacion.html). Mide cuánto informa un dato sobre $\theta$ cerca de cada valor.

**Definición 3.6** (previa de Jeffreys). La **previa de Jeffreys** (*Jeffreys prior*) de un modelo regular $p(y\mid\theta)$ es

$$
\pi_J(\theta)\ \propto\ \sqrt{I(\theta)},\qquad\text{y en varias dimensiones}\qquad \pi_J(\theta)\ \propto\ \sqrt{\det I(\theta)} .\tag{3.2}
$$

**Teorema 3.7** (invariancia de la previa de Jeffreys). Sea $\varphi=h(\theta)$ una reparametrización estrictamente monótona y derivable, de inversa $g$. La previa de Jeffreys calculada con el modelo escrito en $\varphi$ coincide con la que se obtiene al transformar $\pi_J(\theta)$ con [(3.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#eq:bay03-cambio):

$$
\sqrt{I_\varphi(\varphi)}=\sqrt{I_\theta\bigl(g(\varphi)\bigr)}\,\bigl|g'(\varphi)\bigr| .
$$

**Demostración · [Teorema 3.7](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#bay03-invariancia).** La idea es que la información de Fisher se transforma con el cuadrado de la derivada, y su raíz con el valor absoluto de la derivada, que es justo lo que pide el cambio de variable. El modelo en $\varphi$ es $p(y\mid g(\varphi))$, y su función *score* (puntaje), por la regla de la cadena, es $\partial_\varphi\log p(y\mid g(\varphi))=\partial_\theta\log p(y\mid\theta)\big|_{\theta=g(\varphi)}\cdot g'(\varphi)$. La información es la varianza del *score* (o la esperanza de su cuadrado, porque su media es cero):

$$
I_\varphi(\varphi)=E\Bigl[\bigl(\partial_\theta\log p(Y\mid\theta)\bigr)^2\Bigr]_{\theta=g(\varphi)}\,g'(\varphi)^2=I_\theta\bigl(g(\varphi)\bigr)\,g'(\varphi)^2 .
$$

Tomando la raíz, $\sqrt{I_\varphi(\varphi)}=\sqrt{I_\theta(g(\varphi))}\,|g'(\varphi)|$, que es [(3.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#eq:bay03-cambio) aplicada a $\pi_\theta=\sqrt{I_\theta}$. En varias dimensiones, con $J$ la matriz jacobiana de $g$, el *score* se transforma con $J^\top$, la información queda $J^\top I_\theta J$ y $\sqrt{\det(J^\top I_\theta J)}=\sqrt{\det I_\theta}\,|\det J|$. $\blacksquare$

∎

**Ejemplo 3.8** (Jeffreys para la binomial y la Poisson). **Binomial.** Con $\log p(y\mid p)=y\log p+(n-y)\log(1-p)+c$, la segunda derivada es $-y/p^2-(n-y)/(1-p)^2$, y con $E(y)=np$,

$$
I(p)=\frac{n}{p}+\frac{n}{1-p}=\frac{n}{p(1-p)},\qquad \pi_J(p)\propto p^{-1/2}(1-p)^{-1/2}=\text{Beta}\bigl(\tfrac12,\tfrac12\bigr).
$$

Es propia y tiene forma de U: un dato cerca de 0 o de 1 informa mucho ($I(p)\to\infty$), y la previa pone allí más peso: 0,29 de probabilidad en $p<0{,}05$ o $p>0{,}95$, contra 0,10 de la uniforme. Con los seis lotes da la posterior $\text{Beta}(12{,}5;\,288{,}5)$, de media 0,0415 e intervalo de colas (0,0220; 0,0667).

**Poisson.** Con $n$ días y suma $s$, la segunda derivada es $-s/\lambda^2$ y $E(s)=n\lambda$, así que $I(\lambda)=n/\lambda$ y $\pi_J(\lambda)\propto\lambda^{-1/2}$, **impropia**: su integral en $(0,\infty)$ es infinita. Aun así, con las 127 fallas en 60 días la posterior es $\text{Gamma}(127{,}5;\,60)$, de media 2,1250 y colas (1,7722; 2,5094).

*Diagrama: **Información de Fisher y previa de Jeffreys para la binomial.** Izquierda, la información de una celda, $1/(p(1-p))$, mínima en 0,5 y sin límite en los extremos. Derecha, su raíz: la Beta(½, ½) en forma de U frente a la uniforme, con 0,29 de probabilidad en las colas.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#03-diagrama-4))

*Diagrama: **Por qué la previa de Jeffreys es invariante.** Dos caminos de θ a φ: sacar la raíz de la información y transformar la densidad, o reparametrizar el modelo y sacar la raíz de su información. Los dos llegan a $\sqrt{I(\theta)}\,|d\theta/d\varphi|$. Con la uniforme, el primer camino deforma la previa y el segundo no.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#03-diagrama-5))

*Diagrama: **Previas de Jeffreys de los modelos del curso.** Para cada modelo, su información, su previa de Jeffreys y si la posterior es propia: la binomial da la Beta(½, ½); la Poisson, $\lambda^{-1/2}$; la exponencial, $1/\lambda$; la normal, una constante para la media y $1/\sigma$ para la desviación. Para media y desviación juntas, la regla del determinante da $1/\sigma^2$, y la de referencia, $1/\sigma$.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#03-diagrama-6))

**Observación 3.9** (Jeffreys y la regla de parada). La previa de Jeffreys depende del modelo de muestreo, no solo de la verosimilitud. En el [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html) un inspector probó 60 celdas fijas y otro probó hasta la 3.ª defectuosa; las verosimilitudes son proporcionales. Con $n$ fijo, Jeffreys es $\text{Beta}(\frac12,\frac12)$; contando celdas hasta la $r$-ésima defectuosa, $E(N)=r/p$ e $I(p)=r/(p^2(1-p))$, y Jeffreys es $\propto p^{-1}(1-p)^{-1/2}$. Las posteriores salen $\text{Beta}(3{,}5;\,57{,}5)$ y $\text{Beta}(3;\,57{,}5)$, de medias 0,0574 y 0,0496: la previa de Jeffreys viola el principio de verosimilitud que el [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html) defendió. Es el precio de construir la previa mirando el experimento.

### Práctica (en la terminal): La previa de Jeffreys desde la información de Fisher, en R y en Python

Vas a derivar la información de Fisher de la binomial y de la Poisson con un programa, comprobar las fórmulas y comparar las posteriores de Jeffreys con las de la uniforme en los datos de la fábrica. Trabaja en la carpeta `estadistica-bayesiana` del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html), con el entorno activado:

```
# Windows
cd $HOME\estadistica-bayesiana
.venv\Scripts\activate

# macOS y Linux
cd ~/estadistica-bayesiana
source .venv/bin/activate
```

1. En R. El guion usa solo R base (`D()` deriva expresiones), así que corre en R instalado o en webR, en el navegador y sin instalar nada (https://webr.r-wasm.org/latest/): pégalo en la consola. Con R instalado, guárdalo como `jeffreys.R` y córrelo con `Rscript jeffreys.R`.

```
# La previa de Jeffreys de la binomial y de la Poisson, desde la información de Fisher (R base)
ll_b <- expression(y * log(p) + (n - y) * log(1 - p))   # binomial, sin la constante
d2_b <- D(D(ll_b, "p"), "p")
print(d2_b)
info_b <- function(p, n) -eval(d2_b, list(p = p, n = n, y = n * p))   # E[y] = n p
p <- c(0.05, 0.25, 0.5, 0.75, 0.95)
print(data.frame(p = p, I = info_b(p, 1), formula = 1 / (p * (1 - p))))

ll_p <- expression(s * log(lambda) - n * lambda)          # Poisson: n días, suma s
d2_p <- D(D(ll_p, "lambda"), "lambda")
print(d2_p)
info_p <- function(lambda, n) -eval(d2_p, list(lambda = lambda, n = n, s = n * lambda))
lam <- c(0.5, 1, 2, 4)
print(data.frame(lambda = lam, I = info_p(lam, 1), formula = 1 / lam))

# Con los datos de la fábrica: 12 defectuosas en 300 y 127 fallas en 60 días
y <- 12; n <- 300; s <- 127; m <- 60
for (pr in list(c(0.5, 0.5), c(1, 1))) {
  a <- pr[1] + y; b <- pr[2] + n - y
  cat(sprintf("lotes, previa Beta(%.1f, %.1f): Beta(%.1f, %.1f) media %.4f 95%% (%.4f; %.4f)\n",
              pr[1], pr[2], a, b, a / (a + b), qbeta(0.025, a, b), qbeta(0.975, a, b)))
}
for (a0 in c(0.5, 1)) {
  cat(sprintf("fallas, previa lambda^(%.1f): Gamma(%.1f, %d) media %.4f 95%% (%.4f; %.4f)\n",
              a0 - 1, a0 + s, m, (a0 + s) / m, qgamma(0.025, a0 + s, m), qgamma(0.975, a0 + s, m)))
}
cat("P(p < 0,05 o p > 0,95) con Jeffreys:", round(2 * pbeta(0.05, 0.5, 0.5), 4), "; con la uniforme: 0,1\n")
curve(dbeta(x, 0.5, 0.5), 0.001, 0.999, ylim = c(0, 5), xlab = "p", ylab = "densidad previa")
abline(h = 1, lty = 2)
```

2. En Python, con SymPy, guarda este programa como `jeffreys.py` en la carpeta.

```
"""La previa de Jeffreys de la binomial y de la Poisson, desde la información de Fisher.

Uso: python jeffreys.py   (en la carpeta estadistica-bayesiana, junto a celdas.py)
"""
import sympy as sp
import numpy as np
import matplotlib.pyplot as plt
from scipy import stats
from celdas import cargar

p, lam = sp.symbols("p lambda", positive=True)
y, n = sp.symbols("y n", positive=True)

# Binomial: log-verosimilitud de y defectuosas en n celdas (sin la constante)
ll_b = y * sp.log(p) + (n - y) * sp.log(1 - p)
d2 = sp.diff(ll_b, p, 2)
I_b = sp.simplify(-d2.subs(y, n * p))           # E[y] = n p: la segunda derivada es lineal en y
print("Binomial: segunda derivada de log L =", sp.simplify(d2))
print("  I(p) =", I_b, " igual a n/(p(1-p)):", sp.simplify(I_b - n / (p * (1 - p))) == 0)
jef = sp.sqrt(n / (p * (1 - p)) / n)
print("  Jeffreys proporcional a sqrt(I(p)/n) =", jef, "  -> la Beta(1/2, 1/2)")

# Poisson: n días con suma s de fallas
s = sp.symbols("s", positive=True)
ll_p = s * sp.log(lam) - n * lam
d2p = sp.diff(ll_p, lam, 2)
I_p = sp.simplify(-d2p.subs(s, n * lam))          # E[s] = n λ
print("Poisson: segunda derivada de log L =", d2p)
print("  I(lambda) =", I_p, "  Jeffreys proporcional a", sp.sqrt(I_p / n))

# Con los datos de la fábrica: lotes (12 de 300) y fallas (127 en 60 días)
L = cargar("lotes")
yy, nn = int(L.defectuosas.sum()), int(L.celdas.sum())
for nombre, (a0, b0) in {"Jeffreys Beta(1/2, 1/2)": (0.5, 0.5), "uniforme Beta(1, 1)": (1, 1)}.items():
    d = stats.beta(a0 + yy, b0 + nn - yy)
    print(f"lotes, {nombre}: Beta({a0 + yy}, {b0 + nn - yy}) media {d.mean():.4f} "
          f"95 % ({d.ppf(0.025):.4f}; {d.ppf(0.975):.4f})")
F = cargar("fallas")
ss, m = int(F.fallas.sum()), len(F)
for nombre, a0 in {"Jeffreys lambda^(-1/2)": 0.5, "plana": 1.0}.items():
    d = stats.gamma(a0 + ss, scale=1 / m)
    print(f"fallas, {nombre}: Gamma({a0 + ss}, {m}) media {d.mean():.4f} "
          f"95 % ({d.ppf(0.025):.4f}; {d.ppf(0.975):.4f})")

# Gráfica: las dos previas de la binomial y cuánto pesan los extremos
x = np.linspace(0.001, 0.999, 999)
plt.plot(x, stats.beta(0.5, 0.5).pdf(x), label="Jeffreys Beta(½, ½)")
plt.plot(x, np.ones_like(x), "--", label="uniforme Beta(1, 1)")
plt.ylim(0, 5)
plt.xlabel("p")
plt.ylabel("densidad previa")
plt.legend()
print("P(p < 0,05 o p > 0,95): Jeffreys", round(2 * stats.beta(0.5, 0.5).cdf(0.05), 4), " uniforme 0,1")
plt.title("Jeffreys pesa más los extremos, donde un dato informa más")
plt.savefig("jeffreys.png", dpi=120)
plt.show()
```

3. Ejecútalo:

```
python jeffreys.py
```

**Qué observar:** R y SymPy escriben la misma segunda derivada, y al reemplazar $y$ por su media $np$ (o $s$ por $n\lambda$) la tabla de R coincide con $1/(p(1-p))$ y $1/\lambda$ en cada punto: 4 en $p=0{,}5$ y 21,05 en $p=0{,}05$. La raíz de $1/(p(1-p))$ es la $\text{Beta}(\frac12,\frac12)$, que pesa más los extremos: 0,2871 de probabilidad en $p<0{,}05$ o $p>0{,}95$ contra 0,1 de la uniforme. Con los datos de la fábrica, Jeffreys da $\text{Beta}(12{,}5;\,288{,}5)$, media 0,0415 e intervalo (0,0220; 0,0667), y la uniforme $\text{Beta}(13,289)$, media 0,0430 e intervalo (0,0232; 0,0686); en las fallas, $\text{Gamma}(127{,}5;\,60)$ con media 2,1250 contra 2,1333 con la plana. Con 300 celdas y 60 días, la diferencia entre las dos previas «no informativas» ya está en la tercera cifra. El guion de Python tarda unos 3 segundos; el de R, uno.

## Previas impropias y cuándo la posterior sigue siendo propia

La Poisson ya mostró que la regla de Jeffreys puede dar una «densidad» de área infinita. Se usan a menudo, y a veces funcionan.

**Definición 3.10** (previa impropia). Una **previa impropia** (*improper prior*) es una función $\pi(\theta)\ge0$ con $\int\pi(\theta)\,d\theta=\infty$. La **posterior formal** es $\pi(\theta\mid y)=p(y\mid\theta)\pi(\theta)/m(y)$, y es **propia** si $m(y)=\int p(y\mid\theta)\pi(\theta)\,d\theta<\infty$.

Una previa impropia no es una distribución de probabilidad: no se puede muestrear, no tiene previa predictiva y no sirve para la verosimilitud marginal ni para el factor de Bayes del [cap. 6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html), porque $m(y)$ queda definida solo hasta una constante arbitraria. Se justifica como límite de previas propias cada vez más planas, y solo si la posterior existe.

**Proposición 3.11** (la previa de Haldane en la binomial). Con $y$ éxitos en $n$ ensayos y la previa impropia de Haldane $\pi(p)\propto p^{-1}(1-p)^{-1}$, la $\text{Beta}(0,0)$, la posterior es propia si y solo si $0<y<n$, y entonces es $\text{Beta}(y,\,n-y)$, de media $y/n$.

**Demostración · [Proposición 3.11](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#bay03-haldane).** La posterior formal es proporcional a $p^{y-1}(1-p)^{n-y-1}$. Si $y\ge1$ y $n-y\ge1$, los dos exponentes son mayores que $-1$ y la integral en $(0,1)$ es la función beta $B(y,n-y)<\infty$. Si $y=0$, cerca de $0$ el integrando es $p^{-1}(1-p)^{n-1}\ge p^{-1}2^{-(n-1)}$ en $(0,\frac12)$, y $\int_\varepsilon^{1/2}p^{-1}\,dp=\log\frac{1}{2\varepsilon}\to\infty$ cuando $\varepsilon\to0$; si $y=n$, lo mismo cerca de 1. $\blacksquare$

∎

**Proposición 3.12** (la Poisson con π(λ) ∝ 1/λ). Con $n\ge1$ conteos Poisson de suma $s$ y $\pi(\lambda)\propto\lambda^{-1}$, la posterior es propia si y solo si $s>0$, y entonces es $\text{Gamma}(s,\,n)$, de media $\bar y$.

**Demostración · [Proposición 3.12](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#bay03-poisson-impropia).** La posterior formal es $\lambda^{s-1}e^{-n\lambda}$. En el infinito, la exponencial hace la cola integrable siempre. Cerca de 0, $e^{-n\lambda}\ge e^{-n}$ en $(0,1)$, así que la integral converge si y solo si $\int_0^1\lambda^{s-1}d\lambda<\infty$, es decir, si $s-1>-1$. Con $s\ge1$, $\int_0^\infty\lambda^{s-1}e^{-n\lambda}d\lambda=\Gamma(s)/n^s$. $\blacksquare$

∎

**Ejemplo 3.13** (la planta 3, con cero defectuosas en tres celdas). De las veinte plantas de la fábrica, la planta 3 probó solo 3 celdas y ninguna salió defectuosa. Con la previa de Haldane, la posterior es proporcional a $(1-p)^2/p$ y **no existe**: el área crece como $\log(1/\varepsilon)$. Con Jeffreys sí existe, $\text{Beta}(0{,}5;\,3{,}5)$, pero su media es 0,125, tres veces la tasa de cualquier planta de la red. Con la previa de la fábrica sale $\text{Beta}(3,100)$, de media 0,0291. Con tres celdas, la respuesta la pone casi toda la previa, y conviene que sea una que sepa algo: es lo que hará el modelo jerárquico del [cap. 11](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html), que aprende la previa de las otras diecinueve plantas.

Las impropias son peligrosas sobre todo cuando el modelo es grande: en un modelo jerárquico, una previa plana sobre una varianza puede dar una posterior impropia sin que ningún mensaje lo avise, y un muestreador de Monte Carlo por cadenas de Markov (*Markov chain Monte Carlo*, MCMC) devolverá muestras que parecen razonables de una distribución que no existe.

*Diagrama: **Cuándo la previa de Haldane da una posterior propia.** Izquierda, previa por verosimilitud con el lote 1 (2 de 50), una campana, y con la planta 3 (0 de 3), que se dispara en 0 como $1/p$. Derecha, el área desde ε: con el lote 1 se estabiliza; con la planta 3 crece como $\log(1/\varepsilon)$.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#03-diagrama-7))

> **Laboratorio interactivo: Contraejemplo explorable: con una previa impropia, cambia el modelo y el número de datos y mira cuándo la posterior deja de tener área finita**
>
> Elige el modelo (binomial con Beta(0, 0), Poisson con $1/\lambda$ o con $1/\lambda^2$) y mueve el tamaño de la muestra y el conteo. La gráfica de arriba dibuja previa por verosimilitud; la de abajo, el área desde ε, cuando ε baja de $10^{-1}$ a $10^{-12}$. La lectura dice si la posterior es propia, cuál es, y cuánto creció el área de $10^{-6}$ a $10^{-12}$. Los botones cargan la planta 3 y el lote 1.
>
> Arriba, previa por verosimilitud. Abajo, el área desde ε (y hasta 1 − ε en la binomial) con ε cada vez más chico, en escala logarítmica. Si la curva de abajo se aplana, el área es finita y la posterior existe; si sube como una recta, el área es infinita.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#03-lab-4

## Previas de referencia y previas débilmente informativas

José Bernardo (1979) propuso otra regla: la **previa de referencia** (*reference prior*) es la que maximiza, cuando el número de datos crece, la divergencia de Kullback-Leibler esperada entre la previa y la posterior ([Teoría de la información](https://aaramirez.github.io/teoria-de-la-informacion/03-informacion-mutua-y-divergencia.html)): la que deja que los datos digan lo más posible. En modelos regulares de un parámetro coincide con la de Jeffreys. Con varios parámetros se calcula por etapas, ordenando los parámetros por interés, y corrige casos donde Jeffreys falla: para la normal con media y desviación desconocidas da $\pi(\mu,\sigma)\propto1/\sigma$, no $1/\sigma^2$, y con ella el intervalo creíble para $\mu$ coincide con el intervalo $t$ clásico.

La práctica moderna, sobre todo en modelos con muchos parámetros, tomó otro camino: la **previa débilmente informativa** (*weakly informative prior*). No pretende representar ignorancia ni toda la opinión de un experto: solo descarta valores **absurdos** y fija la **escala**. Gelman y coautores (2008) propusieron una Cauchy centrada en 0 y de escala 2,5 para los coeficientes de una regresión logística con las variables reescaladas, y las recomendaciones del equipo de Stan van por ahí.

La herramienta para decidir si una previa es absurda es la **previa predictiva** del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html): simular datos de la previa y preguntarle a alguien que conozca el problema si le parecen posibles. Es una **comprobación predictiva previa** (*prior predictive check*).

**Ejemplo 3.14** (lo que predice cada previa sobre el próximo lote). Con la previa de la fábrica, la previa predictiva de las defectuosas en un lote de 50 es la beta-binomial: 0, 1, 2 y 3 defectuosas con probabilidades 0,290, 0,298, 0,202 y 0,112, y 10 o más con 0,0003. Con la uniforme, cada valor de 0 a 50 tiene probabilidad $1/51$: la uniforme cree que con probabilidad 0,49 un lote tendría **más de 25** defectuosas. Ningún ingeniero de la planta firmaría eso; con Jeffreys, 0,49 también. Que esas dos previas lleguen a posteriores razonables con 300 celdas no quiere decir que fueran razonables antes.

En la regresión logística del banco de pruebas del [cap. 10](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html), el logit de la probabilidad de falla es $\beta x$, con la temperatura $x$ estandarizada. Una previa «vaga» $\beta\sim N(0,10^2)$ parece inofensiva, pero a una desviación típica de temperatura su previa predictiva pone 64,6 % de las probabilidades de falla por debajo de 0,01 o por encima de 0,99: cree que una celda casi seguro falla o casi seguro no falla. Con $N(0;\,1{,}5^2)$ esa fracción baja a 0,2 % y el 85,7 % queda entre 0,1 y 0,9. La previa ancha no era «no informativa»: era informativa y equivocada.

*Diagrama: **Previa predictiva de un lote de 50 celdas.** Barras moradas con la previa de la fábrica, concentradas en 0, 1 y 2 defectuosas; barras azules planas con la uniforme, $1/51$ cada una de 0 a 50. La uniforme predice más de 25 defectuosas con probabilidad 0,49.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#03-diagrama-8))

*Diagrama: **Escalera de previas.** De la menos a la más informativa: impropia plana, Jeffreys o de referencia, débilmente informativa, informativa (la Beta(3, 97), peso de 100 celdas) y terca (Beta(30, 970), peso de 1000). Más allá, la que vale cero en una región, que ningún dato mueve.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#03-diagrama-9))

> **Laboratorio interactivo: Previa débilmente informativa: compara una normal muy ancha y una moderada sobre un coeficiente logístico y mira la previa predictiva de las probabilidades amontonarse en 0 y 1 con la ancha**
>
> Mueve la desviación de la previa ancha ($s_1$, 10 de entrada) y la de la moderada ($s_2$, 1,5), y la temperatura a la que se mira la celda, en desviaciones típicas. Cada panel dibuja el histograma de 4000 probabilidades simuladas con semilla junto a su densidad exacta, $\phi(\operatorname{logit}p/s)/(s\,p(1-p))$. La lectura da la fracción en los extremos y en el centro. Busca el $s_1$ a partir del cual la mitad de las probabilidades caen fuera de (0,01; 0,99).
>
> Modelo del banco de pruebas (cap. 10): logit P(falla) = β·x, con la temperatura x estandarizada. Antes de ver datos, se sortea β de la previa y se calcula la probabilidad de falla de una celda a x desviaciones típicas sobre la media. Así se ve qué cree la previa sobre algo que sí se entiende: probabilidades.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#03-lab-5

> **En la práctica.** **Previas por omisión en el software.** Ningún programa serio usa hoy previas planas en silencio. `rstanarm` y `brms` en R traen previas débilmente informativas escaladas con los datos (por ejemplo, una $t$ de Student para el intercepto) y las muestran con `prior_summary`; Bambi, en Python, hace lo mismo sobre PyMC. PyMC no pone previas por omisión: obliga a escribirlas, y `pm.sample_prior_predictive` simula la previa predictiva en una línea. Para elicitar, PreliZ (del proyecto ArviZ) tiene `maxent`, que da la distribución de máxima entropía con la masa pedida en un intervalo, y el paquete SHELF de R implementa el protocolo de Sheffield. En confiabilidad y mantenimiento predictivo, las previas informativas de fábrica (tasas de falla de hojas de datos o de flotas anteriores) son la norma.

## Análisis de sensibilidad: cuánto cambia la conclusión al cambiar la previa

Una previa razonable rara vez es única. El **análisis de sensibilidad** (*sensitivity analysis*) repite la inferencia con varias previas defendibles y mira si la **decisión** cambia, no solo los números.

**Proposición 3.15** (cuánto mueve la previa a la media posterior). Con previa $\text{Beta}(a,b)$, de media $m=a/(a+b)$, e $y$ defectuosas en $n$ celdas, la media posterior cumple

$$
\Bigl|E(p\mid y)-\frac yn\Bigr|=\frac{a+b}{a+b+n}\,\Bigl|m-\frac yn\Bigr|\ \le\ \frac{a+b}{a+b+n}.\tag{3.3}
$$

Para dos previas beta, las medias posteriores difieren en a lo sumo $\frac{a_1+b_1}{a_1+b_1+n}+\frac{a_2+b_2}{a_2+b_2+n}$, que tiende a 0 como $1/n$.

**Demostración · [Proposición 3.15](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#bay03-peso).** $E(p\mid y)=\frac{a+y}{a+b+n}=\frac{a+b}{a+b+n}\,m+\frac{n}{a+b+n}\,\frac yn$, un promedio ponderado de la media previa y la proporción. Restando $y/n$ queda $\frac{a+b}{a+b+n}(m-\frac yn)$, y $|m-\frac yn|\le1$ porque los dos están en $[0,1]$. La segunda parte es la desigualdad triangular pasando por $y/n$. $\blacksquare$

∎

El peso de la previa es $(a+b)/(a+b+n)$: con 300 celdas, la previa de la fábrica pesa 0,25 y una previa de 1000 celdas, 0,77. Lo que importa es el **peso relativo**, no si la previa es «informativa» en abstracto.

**Ejemplo 3.16** (cinco previas y la regla de alarma). La fábrica abre una revisión de la línea si $P(p>0{,}03\mid y)>0{,}8$. Cinco previas defendibles: la de la experiencia $\text{Beta}(3,97)$, la elicitada, la uniforme, la de Jeffreys y una «terca» $\text{Beta}(30,970)$, 3 % con el peso de 1000 celdas.

| previa | media, 2 de 50 | media, 12 de 300 | $P(p>0{,}03)$, 12 de 300 | alarma |
|---|---|---|---|---|
| experiencia | 0,0333 | 0,0375 | 0,7775 | no |
| elicitada | 0,0334 | 0,0373 | 0,7782 | no |
| uniforme | 0,0577 | 0,0430 | 0,8769 | sí |
| Jeffreys | 0,0490 | 0,0415 | 0,8456 | sí |
| terca | 0,0305 | 0,0323 | 0,6673 | no |

Con el lote 1 solo, las medias van de 0,0305 a 0,0577: la previa manda. Con los seis lotes, cuatro previas quedan entre 0,0373 y 0,0430, pero la decisión **se parte**: la uniforme y Jeffreys abren la revisión y las otras tres no. Si la fábrica viera diez veces más datos con la misma proporción, 120 de 3000, las cinco darían $P(p>0{,}03)$ entre 0,9960 y 0,9991 y la decisión sería unánime. La conclusión honesta con 300 celdas es «la alarma está en el borde y depende de cuánto se crea en la experiencia previa», y eso hay que decirlo en el informe.

*Diagrama: **Análisis de sensibilidad con cinco previas.** Las posteriores con el lote 1 (izquierda), muy separadas, y con los seis lotes (derecha), donde cuatro se juntan y solo la terca sigue lejos.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#03-diagrama-10))

> **Laboratorio interactivo: Sensibilidad: con pocos y con muchos datos, cambia la previa y mide cuánto se mueve la posterior**
>
> Elige cuántos lotes de la fábrica se observaron (0 a 6) y multiplica esos datos por $m$ (1 a 50) para ver qué pasa con muchos más. Marca las previas que quieras comparar. La gráfica dibuja sus posteriores con la línea de 3 %; la tabla de la lectura da la media, el intervalo de colas y $P(p>0{,}03)$ de cada una, y dice si la regla de alarma da lo mismo con todas. ¿Desde qué $m$ la decisión deja de depender de la previa?
>
> Los lotes son los de la fábrica (2, 1, 3, 1, 2 y 3 defectuosas de 50). «Repetir ×m» multiplica las defectuosas y las celdas, como si se hubieran visto m veces más datos con la misma proporción. La regla de alarma de la fábrica abre una revisión si P(p > 0,03 | y) > 0,8.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#03-lab-2

Cuando la conclusión depende de la previa, hay tres salidas honestas: conseguir más datos, justificar mejor la previa (más expertos, datos históricos) o reportar el rango de conclusiones. Lo que no se vale es elegir la previa después de ver cuál da la respuesta que se quería.

## Ejercicios

**Ejercicio 3.1** ★☆☆. Un proveedor dice que su tasa de defectos es 5 %, «con la experiencia de 200 celdas». Escribe la previa beta y su desviación típica.

**Pista.** Pseudo-observaciones: $a+b=200$ y $a/(a+b)=0{,}05$.

**Solución.** $\text{Beta}(10,190)$, con desviación $\sqrt{0{,}05\cdot0{,}95/201}=0{,}0154$.

**Ejercicio 3.2** ★☆☆. Calcula la previa de Jeffreys para la tasa $\lambda$ de una exponencial y la posterior con $n$ tiempos de suma $t$.

**Pista.** $\log p(y\mid\lambda)=\log\lambda-\lambda y$.

**Solución.** La segunda derivada es $-1/\lambda^2$ por observación: $I(\lambda)=n/\lambda^2$ y $\pi_J\propto1/\lambda$, impropia. La posterior es $\lambda^{n-1}e^{-\lambda t}$, una $\text{Gamma}(n,t)$, propia si $n\ge1$.

**Ejercicio 3.3** ★★☆. Si $\sigma\sim U(0,10)$, ¿cuál es la densidad de $v=\sigma^2$? ¿Es plana?

**Pista.** Usa [(3.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#eq:bay03-cambio) con $g(v)=\sqrt v$.

**Solución.** $\pi_v(v)=\frac1{10}\cdot\frac{1}{2\sqrt v}$ en $(0,100)$: no es plana, se dispara cerca de 0. «Uniforme en la desviación» y «uniforme en la varianza» son previas distintas.

**Ejercicio 3.4** ★★☆. Con la previa de Haldane y los seis lotes (12 de 300), da la posterior y compárala con el estimador de máxima verosimilitud.

**Pista.** [Proposición 3.11](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#bay03-haldane).

**Solución.** $\text{Beta}(12,288)$, de media $12/300=0{,}04$, exactamente el estimador de máxima verosimilitud. La de Haldane es la previa que «no agrega celdas ficticias».

**Ejercicio 3.5** ★★☆. Demuestra que con $\pi(\lambda)\propto\lambda^{-c}$, $c\ge0$, y $n\ge1$ conteos Poisson de suma $s$, la posterior es propia si y solo si $s>c-1$.

**Pista.** Imita la demostración de [Proposición 3.12](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#bay03-poisson-impropia).

**Solución.** La posterior formal es $\lambda^{s-c}e^{-n\lambda}$. La cola derecha siempre converge; cerca de 0 converge si y solo si $s-c>-1$. Entonces es $\text{Gamma}(s-c+1,\,n)$. Con $c=1$ basta $s\ge1$; con $c=2$ hacen falta $s\ge2$ fallas.

**Ejercicio 3.6** ★★☆. Calcula la previa de Jeffreys de la geométrica: $N$ celdas probadas hasta la primera defectuosa, $P(N=k)=(1-p)^{k-1}p$. Compárala con la de la binomial.

**Pista.** $E(N)=1/p$.

**Solución.** $\log P=\log p+(N-1)\log(1-p)$; menos la segunda derivada es $1/p^2+(N-1)/(1-p)^2$, con esperanza $1/p^2+(1/p-1)/(1-p)^2=1/(p^2(1-p))$. Jeffreys es $\propto p^{-1}(1-p)^{-1/2}$, impropia, distinta de la $\text{Beta}(\frac12,\frac12)$ de la binomial con la misma verosimilitud.

**Ejercicio 3.7** ★★★. Demuestra que para $N(\mu,\sigma^2)$ con los dos parámetros desconocidos, $\sqrt{\det I(\mu,\sigma)}\propto1/\sigma^2$.

**Pista.** Calcula las segundas derivadas de $-\log\sigma-(y-\mu)^2/(2\sigma^2)$ y sus esperanzas.

**Solución.** $\partial^2_\mu=-1/\sigma^2$; $\partial_\mu\partial_\sigma=-2(y-\mu)/\sigma^3$, de esperanza 0; $\partial^2_\sigma=1/\sigma^2-3(y-\mu)^2/\sigma^4$, de esperanza $-2/\sigma^2$. La información de una observación es $\operatorname{diag}(1/\sigma^2,2/\sigma^2)$, con determinante $2/\sigma^4$ y raíz $\sqrt2/\sigma^2$.

**Ejercicio 3.8** ★★★. Con la previa de la fábrica y la terca $\text{Beta}(30,970)$, ¿cuántas celdas con proporción 4 % hacen falta para que sus medias posteriores difieran en menos de 0,002? Usa [(3.3)](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#eq:bay03-peso).

**Pista.** Con $y/n=0{,}04$, $E(p\mid y)-0{,}04=\frac{a+b}{a+b+n}(m-0{,}04)$ y las dos previas tienen $m=0{,}03$.

**Solución.** La diferencia es $0{,}01\bigl(\frac{1000}{1000+n}-\frac{100}{100+n}\bigr)=\frac{9n}{(1000+n)(100+n)}$. Igualarla a 0,002 da $n^2-3400n+100\,000=0$, con raíces 29,7 y 3370,3: la diferencia es menor que 0,002 con menos de 30 celdas o con más de 3370. Con pocas celdas las dos se quedan cerca de 0,03, y con muchas las dos se acercan a 0,04. Con 300 celdas la diferencia es $0{,}01(0{,}769-0{,}25)=0{,}0052$, como en la tabla (0,0375 contra 0,0323).

## Con la IA

### Prompt para la IA: Elicita mi previa

```
Hazme preguntas, una por una, para elicitar mi previa sobre una proporción que conozco de mi trabajo (por ejemplo, la tasa de devoluciones de un producto): un valor típico, un rango «casi seguro» y la probabilidad de superar un umbral. Después tradúcelas a una beta, dime cuál de mis respuestas no encaja con las otras y muéstrame qué predice esa previa para una muestra de 50.
```

### Prompt para la IA: Revisa mi demostración de la invariancia de Jeffreys

```
Te voy a pasar mi demostración de que la previa de Jeffreys es invariante ante una reparametrización. Revisa la regla de la cadena en el score, el paso de la varianza del score a la información y el valor absoluto de la derivada. Señala el primer error sin darme la demostración completa.
```

## La idea clave

Una previa informativa se elicita pidiendo más afirmaciones que parámetros: «típico 3 %, casi seguro entre 1 % y 6 %» se vuelve la Beta(3,684; 116,65), y el valor típico sirve para comprobar. La uniforme no representa ignorancia, porque deja de ser plana al cambiar de escala; la previa de Jeffreys, $\sqrt{I(\theta)}$, sí es la misma en cualquier escala, aunque depende del diseño del experimento y a menudo es impropia. Una impropia solo sirve si la posterior es propia: con cero defectuosas, la Beta(0, 0) no da posterior. Las previas débilmente informativas fijan la escala y se revisan con su predictiva, y el análisis de sensibilidad dice si la decisión depende de la elección: con 12 de 300, la alarma de la fábrica se parte. **La previa es parte del modelo: se declara, se justifica y se somete a un análisis de sensibilidad.**

## Pruébate

### Pruébate

- **¿Por qué se piden más afirmaciones que parámetros al elicitar?**
  Respuesta: Porque las que sobran sirven para comprobar que la opinión es coherente; con la previa elicitada, el típico 3 % cae en el cuantil 0,55.
- **¿Qué densidad tiene el logit de $p$ si $p$ es uniforme?**
  Respuesta: La logística, $e^\varphi/(1+e^\varphi)^2$, que no es plana.
- **¿Qué previa de Jeffreys tiene la binomial?**
  Respuesta: La Beta(½, ½), proporcional a $p^{-1/2}(1-p)^{-1/2}$.
- **¿Cuándo es propia la posterior con la previa de Haldane?**
  Respuesta: Cuando hay al menos un éxito y al menos un fracaso: $0<y<n$.
- **¿Por qué una previa impropia no sirve para el factor de Bayes?**
  Respuesta: Porque la verosimilitud marginal queda definida solo hasta una constante arbitraria.
- **¿Qué mide el peso $(a+b)/(a+b+n)$?**
  Respuesta: La fracción de la media posterior que aporta la previa; con la de la fábrica y 300 celdas, 0,25.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es la paradoja de Bertrand y qué dice sobre el principio de razón insuficiente?
   Pista: busca «Bertrand paradox chord».
2. ¿Cómo eligen las previas de máxima entropía de Jaynes la distribución con ciertas restricciones?
   Pista: busca «maximum entropy prior Jaynes».
3. ¿Qué son las clases de previas con ε-contaminación y para qué sirven en la robustez bayesiana?
   Pista: busca «epsilon contamination class robust Bayesian».
4. ¿Qué son las previas de complejidad penalizada (PC priors) de Simpson y coautores?
   Pista: busca «penalised complexity priors Simpson 2017».
5. ¿Qué son las previas de coincidencia de probabilidad (probability matching priors)?
   Pista: busca «probability matching prior Welch Peers».

## Para saber más

### Para saber más

- [Jeffreys prior](https://en.wikipedia.org/wiki/Jeffreys_prior) · definición, invariancia y ejemplos, en inglés
- [Prior probability](https://en.wikipedia.org/wiki/Prior_probability) · previas informativas, no informativas e impropias, en inglés
- [Prior Choice Recommendations (Stan)](https://github.com/stan-dev/stan/wiki/Prior-Choice-Recommendations) · las recomendaciones del equipo de Stan para elegir previas, en inglés
- [A weakly informative default prior distribution for logistic and other regression models](https://arxiv.org/abs/0901.4011) · el artículo de Gelman, Jakulin, Pittau y Su (2008), en inglés
- [The formal definition of reference priors](https://arxiv.org/abs/0904.0156) · Berger, Bernardo y Sun (2009), en inglés
- [PreliZ](https://preliz.readthedocs.io/) · biblioteca de Python para elicitar previas, en inglés
- [SHELF](https://shelf.sites.sheffield.ac.uk/) · el protocolo de elicitación de Sheffield, en inglés
