---
titulo: "Contraste bayesiano y selección de modelos"
curso: "Estadística bayesiana"
posicion: "Capítulo 06 de 13"
url: https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
---

# Contraste bayesiano y selección de modelos

*¿La tasa de defectuosas de la fábrica es la nominal de 3 %, o hay que dejarla libre? ¿Las fallas diarias son de Poisson, o hace falta una binomial negativa? Dos modelos para los mismos datos se comparan por lo bien que predijeron lo que pasó. Este capítulo define la verosimilitud marginal, demuestra que es el producto de las predicciones que el modelo hizo lote a lote, construye con ella el factor de Bayes y la navaja de Occam automática, muestra la paradoja de Lindley, deduce el BIC con la aproximación de Laplace y pasa a los criterios que miden la predicción de datos nuevos: DIC, WAIC y la validación cruzada dejando uno fuera. Cierra con las comprobaciones predictivas posteriores y con el promedio de modelos.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html.

El material de Matemática está en proceso de curado: puede tener errores.

Hasta aquí el modelo estaba dado y la pregunta era el parámetro. Ahora hay varios modelos para los mismos datos y la pregunta es cuál usar. Inferencia estadística respondió con el contraste de hipótesis y el valor p ([Inferencia, cap. 7](https://aaramirez.github.io/mate-inferencia/07-neyman-pearson.html)) y con la razón de verosimilitudes ([Inferencia, cap. 8](https://aaramirez.github.io/mate-inferencia/08-razon-de-verosimilitudes.html)). La respuesta bayesiana trata el modelo como un parámetro más, con su previa y su posterior, y mide cada modelo por lo bien que **predijo** los datos.

## La verosimilitud marginal: cuánto predijo el modelo antes de ver los datos

> **Imagínalo así.** Dos meteorólogos dan pronósticos todos los días. Uno es prudente: «mañana, entre 0 y 40 milímetros de lluvia». El otro se compromete: «entre 5 y 10». Al cabo de un mes, se suma cuánta probabilidad le dio cada uno a la lluvia que de hecho cayó. El prudente nunca falla del todo, pero reparte tanto que le toca poco a cada día; el comprometido gana si acierta y pierde mucho si no. La **verosimilitud marginal** es ese puntaje acumulado.

**Observación 6.1** (La fábrica y sus dos preguntas). Celdas Ejemplo encontró 2, 1, 3, 1, 2 y 3 defectuosas en seis lotes de 50: 12 de 300. El modelo $M_0$ dice que la tasa es la nominal, $p=0{,}03$. El modelo $M_1$ deja $p$ libre con una previa: la uniforme o la de la fábrica, $\text{Beta}(3,97)$. Las 60 fallas diarias de la línea suman 127, con media 2,1167 y varianza 2,5794; con previa $\text{Gamma}(5,2)$, la Poisson da la posterior $\text{Gamma}(132,62)$ ([cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html)). La varianza mayor que la media sugiere probar una binomial negativa. Los datos son ficticios y salen de `celdas.py` con semilla 2026.

**Definición 6.2** (verosimilitud marginal). Sea $M$ un modelo con verosimilitud $p(y\mid\theta,M)$ y previa propia $\pi(\theta\mid M)$. Su **verosimilitud marginal** o **evidencia** (*marginal likelihood*, *evidence*) es

$$
m(y\mid M)=\int_\Theta p(y\mid\theta,M)\,\pi(\theta\mid M)\,d\theta ,\tag{6.1}
$$

la densidad previa predictiva del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html) evaluada en los datos observados. Si $M$ no tiene parámetros libres, $m(y\mid M)=p(y\mid M)$.

Es el denominador de Bayes, el que se ignoraba porque no depende de $\theta$. Ahora es el protagonista: no depende de $\theta$, pero sí del modelo. Para $M_0$, con $p=0{,}03$ fija, es la probabilidad binomial de los seis lotes. Para $M_1$ con previa $\text{Beta}(a,b)$, es la beta-binomial:

$$
m(y\mid M_1)=\prod_{j=1}^{6}\binom{50}{y_j}\cdot\frac{B(a+12,\ b+288)}{B(a,b)} .
$$

**Teorema 6.3** (la evidencia es el producto de las predictivas secuenciales). Si las observaciones $y_1,\dots,y_n$ son condicionalmente independientes dado $\theta$, entonces

$$
m(y_{1:n})=\prod_{i=1}^{n}p(y_i\mid y_{1:i-1}),\qquad p(y_i\mid y_{1:i-1})=\int p(y_i\mid\theta)\,\pi(\theta\mid y_{1:i-1})\,d\theta ,\tag{6.2}
$$

donde $\pi(\theta\mid y_{1:0})=\pi(\theta)$. En particular, $\log m(y)$ es la suma de los logaritmos de las probabilidades que el modelo le dio a cada dato antes de verlo, con lo aprendido de los anteriores.

**Demostración · [Teorema 6.3](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#bay06-secuencial).** La densidad conjunta de los datos bajo el modelo es $m(y_{1:n})$. Por la regla de la cadena, $m(y_{1:n})=\prod_i m(y_i\mid y_{1:i-1})$, con $m(y_i\mid y_{1:i-1})=m(y_{1:i})/m(y_{1:i-1})$. Falta ver que este cociente es la predictiva. Con la independencia condicional, $m(y_{1:i})=\int p(y_i\mid\theta)\,p(y_{1:i-1}\mid\theta)\,\pi(\theta)\,d\theta$. Dividiendo por $m(y_{1:i-1})$ y usando Bayes, $p(y_{1:i-1}\mid\theta)\pi(\theta)/m(y_{1:i-1})=\pi(\theta\mid y_{1:i-1})$, así que

$$
\frac{m(y_{1:i})}{m(y_{1:i-1})}=\int p(y_i\mid\theta)\,\pi(\theta\mid y_{1:i-1})\,d\theta=p(y_i\mid y_{1:i-1}).
$$

Multiplicando de $i=1$ a $n$, el producto es telescópico y da $m(y_{1:n})/m(y_{1:0})=m(y_{1:n})$, porque $m(y_{1:0})=1$. $\square$

∎

El teorema dice qué mide la evidencia: el desempeño del modelo como **pronosticador**, dato a dato, sin mirar el dato antes de pronosticarlo. Y el orden no importa: el producto es el mismo en cualquier orden, porque el lado izquierdo es simétrico.

*Diagrama: **La evidencia como producto de predictivas.** Para cada lote, la probabilidad que cada modelo le dio al resultado antes de verlo. La previa uniforme le dio solo 0,020 al primer lote; después aprende, pero ya pagó.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#06-diagrama-1))

Con los seis lotes, $\log m=-9{,}04$ para $p=0{,}03$, $-9{,}50$ para la previa $\text{Beta}(3,97)$ y $-12{,}13$ para la uniforme. La uniforme empezó diciendo que cualquier tasa entre 0 y 1 era igual de posible, así que le dio a «2 defectuosas en 50» una probabilidad de $1/51=0{,}0196$; la de la fábrica le dio 0,2016. Esa primera predicción explica casi toda la diferencia.

## El factor de Bayes y las probabilidades posteriores de los modelos

**Definición 6.4** (factor de Bayes). El **factor de Bayes** (*Bayes factor*) de $M_0$ frente a $M_1$ es el cociente de sus evidencias,

$$
B_{01}(y)=\frac{m(y\mid M_0)}{m(y\mid M_1)},\qquad B_{10}=1/B_{01}.\tag{6.3}
$$

Con probabilidades previas $P(M_0)$ y $P(M_1)$ para los modelos, Bayes aplicado al índice del modelo da

$$
\frac{P(M_0\mid y)}{P(M_1\mid y)}=B_{01}(y)\cdot\frac{P(M_0)}{P(M_1)} .\tag{6.4}
$$

Es la forma de Bayes con apuestas: **apuesta posterior = factor de Bayes × apuesta previa**. El factor es la parte que ponen los datos; la apuesta previa, la que pone quien decide. Con dos modelos y previa ½ a cada uno, $P(M_0\mid y)=B_{01}/(1+B_{01})$.

**Ejemplo 6.5** (¿la tasa es la nominal?). Con 12 de 300 y la uniforme como previa de $M_1$, $B_{01}=e^{-9{,}039+12{,}130}=22{,}0$: los datos favorecen 22 a 1 a la tasa nominal, y con apuestas previas parejas $P(M_0\mid y)=0{,}957$. Con la previa de la fábrica, $B_{01}=1{,}59$ y $P(M_0\mid y)=0{,}614$: los dos modelos predijeron casi lo mismo, porque la previa ya estaba concentrada cerca de 3 %. Con Jeffreys, $B_{01}=13{,}65$. El valor p bilateral de la prueba binomial de $p=0{,}03$ es 0,306: tampoco rechaza.

*Diagrama: **Lo que predecía cada modelo para el total.** Las tres previas predictivas de las defectuosas en 300. En el 12 observado, las alturas son 0,0731, 0,0460 y 0,0033; sus cocientes son los factores 1,59 y 22,0.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#06-diagrama-2))

El factor de Bayes no es un valor p. El valor p mide qué tan raro es el dato bajo $H_0$, sin mirar ninguna alternativa; el factor compara dos predicciones. Y su escala se lee directamente. Kass y Raftery (1995) propusieron una tabla para $B$ a favor de un modelo: de 1 a 3, apenas mencionable; de 3 a 20, positiva; de 20 a 150, fuerte; más de 150, muy fuerte.

*Diagrama: **La escala de Kass y Raftery.** Los factores del capítulo sobre la escala logarítmica: 22,0 es evidencia fuerte; 1,59 y 2,48, apenas mencionables.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#06-diagrama-4))

> **Laboratorio interactivo: Dos modelos para la misma muestra: mueve los datos y mira cómo cambia el factor de Bayes y la probabilidad de cada modelo**
>
> Mueve las defectuosas $y$, el número de celdas $n$, la tasa $p_0$ de $M_0$ y la probabilidad previa de $M_0$. La primera gráfica muestra las dos previas predictivas de $y$; el factor de Bayes es el cociente de sus alturas en el dato. La segunda dibuja $\log_{10}B_{01}$ para todos los $y$ posibles, con las líneas de la escala de Kass y Raftery, y la barra de las probabilidades posteriores de los modelos. Prueba 18 en 300 con previa uniforme: el valor p es 0,006 y $B_{01}=0{,}78$, apenas a favor de $M_1$.
>
> Abajo: log₁₀ B₀₁ para cada y posible (arriba de 0 gana M₀), con líneas punteadas en B = 3, 20 y 150 hacia cada lado, y la barra de P(M₀ | y) y P(M₁ | y).
>
> El factor de Bayes es el cociente de las dos alturas en el dato observado: cuánto mejor lo predijo M₀ que M₁ antes de verlo. Mueve y y mira cuándo gana cada modelo; luego cambia la previa de M₁.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#06-lab-1

Tres advertencias. Primera: la previa de $\theta$ dentro de cada modelo **importa**, y no se olvida con muchos datos como pasaba con la posterior ([cap. 5](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html)): cambiarla de la uniforme a la de la fábrica bajó el factor de 22,0 a 1,59. Segunda: por la misma razón, **no se puede usar una previa impropia** para un parámetro que está en un modelo y no en el otro. Si $\pi(\theta)=c$ con $c$ arbitraria, $m(y\mid M_1)$ queda multiplicada por $c$ y el factor también. Tercera: cuando los dos modelos comparten un parámetro con el mismo papel, como la $\lambda$ de las fallas, la constante aparece arriba y abajo y sí se cancela.

## La navaja de Occam automática: por qué el factor de Bayes castiga la complejidad

Un modelo con más parámetros ajusta mejor: la verosimilitud máxima de $M_1$ en $\hat p=0{,}04$ es $e^{-8{,}571}$, más alta que la de $M_0$ en $0{,}03$, $e^{-9{,}039}$. La razón de verosimilitudes favorece a $M_1$ por 1,60, y ningún modelo con $p$ libre puede quedar por debajo de uno con $p$ fija. Sin embargo, la evidencia de $M_1$ con la uniforme es mucho menor. La razón es que $m(y)$ **es una distribución sobre los datos**: suma 1 entre todos los resultados posibles.

*Diagrama: **Occam como reparto.** El modelo simple predice pocos conjuntos de datos y les da mucha probabilidad; el flexible predice muchos y le toca poca a cada uno. Donde caen los datos que el simple explica, gana el simple.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#06-diagrama-3))

La aproximación de Laplace del [cap. 5](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html) lo dice con una fórmula. Aplicada a la integral [(6.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#eq:bay06-marginal) en una dimensión,

$$
m(y)\approx \underbrace{p(y\mid\hat\theta)}_{\text{mejor ajuste}}\times\underbrace{\pi(\hat\theta)\sqrt{2\pi}\,\sigma_{\text{post}}}_{\text{factor de Occam}},\tag{6.5}
$$

con $\sigma_{\text{post}}$ la desviación de la normal de Laplace. El **factor de Occam** es, más o menos, el ancho de la posterior dividido por el ancho de la previa: la fracción del espacio de parámetros que sobrevive a los datos. Con la uniforme, $\pi(\hat p)=1$ y $\sigma_{\text{post}}=0{,}0113$: el factor vale $0{,}0284$, $\log=-3{,}56$. Entonces $\log m\approx-8{,}571-3{,}563=-12{,}134$, frente al exacto $-12{,}130$. $M_1$ ajusta mejor por $e^{0{,}47}$ y paga $e^{-3{,}56}$ por haber reservado probabilidad para tasas que los datos descartaron.

> **Laboratorio interactivo: Navaja de Occam: compara un modelo rígido y uno flexible y mira cómo cada uno reparte su probabilidad entre todos los conjuntos de datos posibles**
>
> Para un lote de 50, la probabilidad que le da cada modelo a cada número de defectuosas: el rígido con $p=0{,}03$ y el flexible con $p\sim\text{Beta}$, de centro y peso ajustables. El sombreado marca dónde gana el rígido y la lectura cuenta cuántos resultados necesita cada uno para juntar el 95 %. Con «M₁ uniforme», el flexible le da $1/51$ a cada resultado; con «M₁ = previa de la fábrica», casi coincide con el rígido. Mueve el dato observado hasta donde la flexibilidad paga.
>
> Cada modelo reparte una probabilidad total de 1 entre los 51 resultados posibles. Baja el peso de la previa: M₁ se vuelve flexible, cubre más resultados y le da menos a cada uno. Súbelo: M₁ se parece cada vez más a M₀.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#06-lab-4

## La paradoja de Lindley y la sensibilidad a previas difusas

La sensibilidad a la previa tiene un caso extremo. Un auditor de calidad prueba 20 000 celdas y encuentra 655 defectuosas: $\hat p=0{,}0328$, con $z=2{,}28$ y valor p bilateral 0,024 contra $p=0{,}03$. La prueba clásica rechaza al 5 %. Con la uniforme como previa de $M_1$, $B_{01}=25{,}4$: evidencia fuerte **a favor** de la tasa nominal. Con 100 000 celdas y 3110 defectuosas, el valor p es 0,042 y $B_{01}=93{,}1$. Es la **paradoja de Lindley** (Lindley, 1957), y la normal permite verla entera.

**Proposición 6.6** (factor de Bayes para la media normal). Sean $y_1,\dots,y_n$ independientes $N(\theta,\sigma^2)$ con $\sigma$ conocida. Se compara $H_0:\theta=0$ con $H_1:\theta\sim N(0,\tau^2)$. Con $z=\sqrt n\,\bar y/\sigma$ y $r=n\tau^2/\sigma^2$,

$$
B_{01}=\sqrt{1+r}\;\exp\Bigl(-\frac{z^2}{2}\,\frac{r}{1+r}\Bigr).\tag{6.6}
$$

Para $z$ fijo, $B_{01}\to\infty$ cuando $r\to\infty$, ya sea porque crece $\tau$ o porque crece $n$. Si $|z|>1$, el mínimo sobre $r$ se alcanza en $r=z^2-1$ y vale $|z|\,e^{-(z^2-1)/2}$.

**Demostración · [Proposición 6.6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#bay06-lindley).** La media $\bar y$ es suficiente y la parte de la verosimilitud que no depende de $\theta$ es la misma en los dos modelos, así que se cancela y basta comparar las densidades de $\bar y$. Bajo $H_0$, $\bar y\sim N(0,\sigma^2/n)$. Bajo $H_1$, $\bar y=\theta+(\bar y-\theta)$ es la suma de dos normales independientes, $N(0,\tau^2)$ y $N(0,\sigma^2/n)$, así que $\bar y\sim N(0,\tau^2+\sigma^2/n)$. Con $v_0=\sigma^2/n$ y $v_1=\tau^2+\sigma^2/n=v_0(1+r)$,

$$
B_{01}=\frac{(2\pi v_0)^{-1/2}e^{-\bar y^2/(2v_0)}}{(2\pi v_1)^{-1/2}e^{-\bar y^2/(2v_1)}}=\sqrt{\frac{v_1}{v_0}}\exp\Bigl(-\frac{\bar y^2}{2v_0}\Bigl(1-\frac{v_0}{v_1}\Bigr)\Bigr)=\sqrt{1+r}\,\exp\Bigl(-\frac{z^2}{2}\frac{r}{1+r}\Bigr),
$$

porque $\bar y^2/v_0=z^2$ y $1-1/(1+r)=r/(1+r)$. Cuando $r\to\infty$, el exponente tiende a $-z^2/2$, que es finito, y $\sqrt{1+r}\to\infty$. Para el mínimo, $g(r)=\log B_{01}=\tfrac12\log(1+r)-\tfrac{z^2}{2}\tfrac{r}{1+r}$ tiene $g'(r)=\tfrac{1}{2(1+r)}-\tfrac{z^2}{2(1+r)^2}=\tfrac{(1+r)-z^2}{2(1+r)^2}$, que es negativa para $1+r<z^2$ y positiva después. El mínimo está en $1+r=z^2$, donde $B_{01}=|z|\,e^{-(z^2-1)/2}$. $\square$

∎

Con $z=1{,}96$, justo en el borde del 5 %, la previa normal **más favorable** a la alternativa da $B_{01}=0{,}473$: apuestas de 2,1 a 1 contra $H_0$, evidencia apenas mencionable. Con $z=2{,}2$, el mínimo es 0,323. Un valor p de 0,05 es mucha menos evidencia de lo que su nombre sugiere; esta es una de las razones del debate de 2019 sobre «abandonar la significancia estadística».

*Diagrama: **La paradoja de Lindley.** Con $z=2{,}2$ fijo, el factor $B_{01}$ según qué tan difusa es la previa de la alternativa: baja hasta 0,323 en $nτ^2/σ^2=3{,}84$ y después crece sin límite, aunque el valor p siga siendo 0,028.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#06-diagrama-5))

La lectura no es que una de las dos respuestas esté mal: contestan preguntas distintas. Con $n$ grande y $z$ fijo, $\bar y=z\sigma/\sqrt n$ es diminuto. El valor p dice que $\theta=0$ exactamente es poco creíble; el factor dice que, entre «exactamente 0» y «cualquier cosa del orden de $\tau$», el dato está mucho más cerca de lo primero. Si la pregunta práctica es si la tasa se alejó **en algo que importe**, ninguna de las dos la contesta: hace falta definir qué diferencia importa, como en el criterio de Kruschke que compara el intervalo creíble con una región de equivalencia práctica (ROPE, *region of practical equivalence*).

> **Laboratorio interactivo: La paradoja de Lindley: ensancha la previa de la alternativa y mira cómo el factor de Bayes favorece a la nula aunque el valor p sea pequeño**
>
> Fija el estadístico $z$ y mueve el ancho $\tau/\sigma$ de la previa de $H_1$ y el tamaño de muestra $n$. La gráfica de arriba es $B_{01}$ en escala logarítmica según $\tau$; la de abajo, la previa de $\theta$ y la verosimilitud de la media. Pulsa «Ensanchar la previa ×10» varias veces: el valor p no cambia, y el factor pasa de favorecer a $H_1$ a favorecer a $H_0$. «La previa más favorable a H₁» lleva al mínimo de [(6.6)](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#eq:bay06-lindley).
>
> El valor p solo depende de z, no de τ. El factor de Bayes sí: una previa muy ancha reparte la probabilidad de H₁ en valores de θ enormes que los datos descartan, y H₁ predice mal. Pulsa «Ensanchar» varias veces.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#06-lab-2

## BIC como aproximación del factor de Bayes (deducción)

Schwarz (1978) buscó una aproximación de $\log m(y)$ que no necesitara la previa: el **criterio de información bayesiano** (BIC, *Bayesian information criterion*). Sale de Laplace.

**Teorema 6.7** (el BIC aproxima la evidencia). Sea un modelo regular con $d$ parámetros, $n$ observaciones independientes e idénticamente distribuidas, estimador de máxima verosimilitud $\hat\theta$ interior y previa continua y positiva en $\hat\theta$. Entonces

$$
\log m(y)=\log p(y\mid\hat\theta)-\frac d2\log n+O_p(1),\tag{6.7}
$$

y el **criterio de información bayesiano** $\text{BIC}=-2\log p(y\mid\hat\theta)+d\log n$ cumple $\text{BIC}=-2\log m(y)+O_p(1)$. Así, $\tfrac12(\text{BIC}_1-\text{BIC}_0)$ aproxima $\log B_{01}$.

**Demostración · [Teorema 6.7](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#bay06-bic).** Sea $h(\theta)=\log p(y\mid\theta)+\log\pi(\theta)$, con máximo en $\tilde\theta$, y $H=-\nabla^2h(\tilde\theta)$. La aproximación de Laplace ([Proposición 5.8](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#bay05-laplace)) aplicada a $m(y)=\int e^{h(\theta)}d\theta$ da

$$
\log m(y)=\log p(y\mid\tilde\theta)+\log\pi(\tilde\theta)+\frac d2\log(2\pi)-\frac12\log\det H+o_p(1).
$$

Se reemplaza cada término. Como $\log\pi$ no crece con $n$ y $\log p(y\mid\theta)$ es una suma de $n$ términos, $\tilde\theta-\hat\theta=O_p(1/n)$; y como el gradiente de $\log p(y\mid\cdot)$ se anula en $\hat\theta$, el desarrollo de Taylor da $\log p(y\mid\tilde\theta)=\log p(y\mid\hat\theta)+O_p(1/n)$. Por la ley de los grandes números, $H=n\,\bar I+O_p(\sqrt n)$, con $\bar I$ la información de Fisher de una observación en $\hat\theta$, que es definida positiva; entonces $\log\det H=d\log n+\log\det\bar I+o_p(1)$. Los términos $\log\pi(\tilde\theta)$, $\tfrac d2\log 2\pi$ y $\log\det\bar I$ son $O_p(1)$. Juntando, $\log m(y)=\log p(y\mid\hat\theta)-\tfrac d2\log n+O_p(1)$, y al multiplicar por $-2$ sale el BIC. $\square$

∎

El término $\tfrac d2\log n$ es el factor de Occam: cada parámetro libre cuesta $\tfrac12\log n$ en la escala logarítmica. El precio de la deducción es el $O_p(1)$, que contiene la previa y no se anula. Para los lotes, el BIC de $M_1$ supera al de $M_0$ por $-0{,}94+\log300=4{,}77$, así que $B_{01}\approx e^{2{,}38}=10{,}9$: está entre el 22,0 de la uniforme y el 1,59 de la previa de la fábrica, y no es ninguno de los dos. El BIC corresponde a una previa con la información de una sola observación (la previa de información unitaria de Kass y Wasserman); sirve para ordenar modelos con muchos datos y no para dar un número fino.

## Criterios predictivos: DIC, WAIC y validación cruzada dejando uno fuera (LOO)

La evidencia mide cómo predijo el modelo **antes** de ver los datos, con la previa. Otra pregunta, a menudo más útil, es cómo predecirá datos **nuevos** con la posterior. Si $p_t$ es la distribución verdadera de un dato nuevo $\tilde y_i$, la cantidad que se quiere es la **densidad predictiva logarítmica esperada** (*expected log predictive density*)

$$
\text{elpd}=\sum_{i=1}^{n}\int p_t(\tilde y_i)\,\log p(\tilde y_i\mid y)\,d\tilde y_i .\tag{6.8}
$$

Maximizar elpd es lo mismo que minimizar la divergencia de Kullback-Leibler de la predictiva a la verdad, porque difieren en un término que no depende del modelo ([Teoría de la información, cap. 3](https://aaramirez.github.io/teoria-de-la-informacion/03-informacion-mutua-y-divergencia.html)). No se conoce $p_t$, así que hay que estimarla con los mismos datos. Con muestras $\theta^{(1)},\dots,\theta^{(S)}$ de la posterior, el ajuste dentro de la muestra es

$$
\text{lppd}=\sum_{i=1}^{n}\log\Bigl(\frac1S\sum_{s=1}^{S}p(y_i\mid\theta^{(s)})\Bigr),
$$

que es optimista: el modelo ya vio $y_i$. Los criterios le restan una penalización.

**Definición 6.8** (criterios de la desviación y ampliamente aplicable). El **criterio de información de la desviación** (DIC, *deviance information criterion*; Spiegelhalter y otros, 2002) es $\text{DIC}=-2\log p(y\mid\bar\theta)+2p_D$, con $\bar\theta$ la media posterior y $p_D=2\bigl(\log p(y\mid\bar\theta)-E_{\theta\mid y}\log p(y\mid\theta)\bigr)$. El **criterio de información ampliamente aplicable** (WAIC, *widely applicable information criterion*; Watanabe, 2010) es

$$
\text{WAIC}=-2\,(\text{lppd}-p_{\text{waic}}),\qquad p_{\text{waic}}=\sum_{i=1}^{n}\operatorname{Var}_{\theta\mid y}\bigl(\log p(y_i\mid\theta)\bigr).\tag{6.9}
$$

Los dos están en la escala de la desviación, $-2\times$ log densidad: menor es mejor. $p_D$ y $p_{\text{waic}}$ son **números efectivos de parámetros**.

DIC usa un solo punto, la media posterior, y falla cuando esa media no representa a la posterior (posteriores asimétricas o multimodales, parámetros discretos). WAIC usa la posterior completa y funciona punto por punto. Watanabe demostró que WAIC es asintóticamente equivalente a la validación cruzada dejando uno fuera, incluso en modelos **singulares** como las mezclas y las redes neuronales, donde la información de Fisher no es invertible y el BIC no vale. Aquí se enuncia sin demostración.

La tercera vía estima elpd directamente con la **validación cruzada dejando uno fuera** (LOO, *leave-one-out*): predecir cada dato con el modelo ajustado **sin** ese dato, $\text{elpd}_{\text{loo}}=\sum_i\log p(y_i\mid y_{-i})$, como en [Aprendizaje estadístico](https://aaramirez.github.io/aprendizaje-estadistico/04-validacion.html) con $K=n$. Reajustar $n$ veces es caro, pero no hace falta.

**Proposición 6.9** (LOO con una sola posterior). Si las observaciones son condicionalmente independientes dado $\theta$, $\pi(\theta\mid y_{-i})\propto\pi(\theta\mid y)/p(y_i\mid\theta)$ y

$$
p(y_i\mid y_{-i})=\frac{1}{E_{\theta\mid y}\bigl[1/p(y_i\mid\theta)\bigr]} .\tag{6.10}
$$

**Demostración · [Proposición 6.9](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#bay06-loo).** Por la independencia condicional, $\pi(\theta\mid y)\propto p(y_i\mid\theta)\,p(y_{-i}\mid\theta)\,\pi(\theta)\propto p(y_i\mid\theta)\,\pi(\theta\mid y_{-i})$, de donde $\pi(\theta\mid y_{-i})=c\,\pi(\theta\mid y)/p(y_i\mid\theta)$ con $c^{-1}=\int\pi(\theta\mid y)/p(y_i\mid\theta)\,d\theta=E_{\theta\mid y}[1/p(y_i\mid\theta)]$. Entonces $p(y_i\mid y_{-i})=\int p(y_i\mid\theta)\,\pi(\theta\mid y_{-i})\,d\theta=c\int\pi(\theta\mid y)\,d\theta=c$. $\square$

∎

Con muestras, [(6.10)](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#eq:bay06-loo) es un muestreo de importancia con pesos $r_s=1/p(y_i\mid\theta^{(s)})$, el tema del [cap. 7](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html). Si $y_i$ es un dato influyente, unos pocos pesos son enormes y su varianza puede ser infinita. Vehtari, Gelman y Gabry (2017) proponen el **muestreo de importancia suavizado con Pareto** (PSIS, *Pareto smoothed importance sampling*): ajustar una distribución de Pareto generalizada a los pesos más grandes y reemplazarlos por sus cuantiles. El parámetro de forma estimado, $\hat k$, es un diagnóstico: con $\hat k<0{,}5$ los pesos tienen varianza finita; hasta 0,7 la estimación sigue siendo útil; por encima de 0,7, no es confiable y hay que reajustar sin ese dato. Sus propiedades se enuncian aquí con esa referencia.

*Diagrama: **La escalera de los criterios.** Arriba, la evidencia y el BIC, que miden cuánto predijo el modelo antes; abajo, DIC, WAIC y LOO, que estiman cuánto predecirá después. A la derecha, los valores para las fallas con Poisson y con binomial negativa, todos en la escala de $-2\times\log$: menor es mejor.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#06-diagrama-6))

**Ejemplo 6.10** (Poisson o binomial negativa para las fallas). La binomial negativa da a cada día media $\lambda$ y varianza $\lambda+\kappa\lambda^2$, con la misma previa $\text{Gamma}(5,2)$ para $\lambda$ y $\kappa\sim\text{Exp}(1)$ para la sobredispersión; con $\kappa=0$ es la Poisson. Las evidencias son $-109{,}87$ y $-110{,}77$: $B=2{,}48$ a favor de la Poisson, y $P(\text{Poisson}\mid y)=0{,}712$. La posterior de $\kappa$ tiene mediana 0,134 e intervalo (0,0075; 0,404): poca sobredispersión, compatible con que no haya ninguna. Los criterios predictivos casi empatan: WAIC 218,49 y 218,58, DIC 218,26 y 218,66, $\text{elpd}_{\text{loo}}$ $-109{,}25$ (error estándar 6,04) y $-109{,}29$ (5,08), todos con $\hat k<0{,}7$. La diferencia es mucho menor que su error estándar: con 60 días, los dos modelos predicen igual de bien. El BIC, 220,39 contra 223,47, sugiere $B\approx4{,}7$, otra vez lejos del exacto.

El factor de Bayes depende de la previa de $\kappa$; los criterios predictivos, casi nada. Si la previa se pone en cambio sobre $\phi=1/\kappa$, con $\phi\sim\text{Gamma}(2;\,0{,}1)$ (forma y tasa, media 20), el factor pasa a 0,67 y la balanza se inclina hacia la binomial negativa. Es Lindley otra vez: la evidencia castiga los valores de $\kappa$ que la previa consideraba y los datos descartan.

> **Laboratorio interactivo: LOO paso a paso: quita una observación a la vez y mira la densidad predictiva de cada punto y su k de Pareto señalar los influyentes**
>
> La regresión de la autonomía de 30 baterías sobre la temperatura, con previa plana. Toca un punto o pulsa «Quitar la siguiente»: la recta discontinua es la ajustada sin esa batería. Abajo, para cada batería, $\log p(y_i\mid y_{-i})$ exacto (30 reajustes) y por PSIS con 2000 muestras de una sola posterior, y el $\hat k$ de cada una. Con «La batería 16, tres horas arriba», ese punto se vuelve atípico, su $\hat k$ pasa de 0,7 y PSIS deja de coincidir con el exacto. Mueve su autonomía con el deslizador para ver dónde cruza el umbral.
>
> LOO pregunta qué tan bien se predice cada batería con un modelo que no la vio. Reajustar 30 veces es caro; PSIS lo estima con las mismas muestras de la posterior, repesadas. El k de Pareto avisa cuándo ese atajo falla: por encima de 0,7, hay que reajustar sin el punto.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#06-lab-5

*Diagrama: **El k de Pareto señala al influyente.** En verde, el $\hat k$ de las 30 baterías con los datos originales, todos bajo 0,7; en anaranjado, con la batería 16 tres horas arriba: su $\hat k$ sube a 1,38 y elpd_loo cae de −25,90 a −46,78.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#06-diagrama-9))

### Práctica (en la terminal): WAIC y LOO para dos regresiones con PyMC y ArviZ

Vas a ajustar dos regresiones de la autonomía de las 30 baterías, una solo con la temperatura y otra con la temperatura y los ciclos, y a compararlas con WAIC y LOO. Trabaja en la carpeta `estadistica-bayesiana` del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html), con el entorno activado:

```
# Windows
cd $HOME\estadistica-bayesiana
.venv\Scripts\activate

# macOS y Linux
cd ~/estadistica-bayesiana
source .venv/bin/activate
```

1. Guarda este programa como `waic_loo.py` en la carpeta.

```
"""WAIC y LOO para dos regresiones de la autonomía ajustadas con PyMC.

Uso: python waic_loo.py   (en la carpeta estadistica-bayesiana, con el entorno activado)
"""
import numpy as np
import matplotlib.pyplot as plt
import pymc as pm
import arviz as az
from celdas import cargar

d = cargar("regresion")
y = d.horas.to_numpy(copy=True)
# y[15] += 3                                 # prueba: vuelve atípica la batería 16 y mira su k
temp = d.temperatura.to_numpy() - 25          # centradas: el intercepto es la autonomía a 25 °C
cic = d.ciclos.to_numpy() - 4                 # y a 400 ciclos

def ajustar(con_ciclos):
    with pm.Model():
        b0 = pm.Normal("b0", 12, 5)
        bt = pm.Normal("bt", 0, 1)
        mu = b0 + bt * temp
        if con_ciclos:
            bc = pm.Normal("bc", 0, 1)
            mu = mu + bc * cic
        sigma = pm.HalfNormal("sigma", 1)
        pm.Normal("y", mu, sigma, observed=y)
        return pm.sample(draws=1000, tune=1000, chains=4, cores=1, random_seed=2026,
                         idata_kwargs={"log_likelihood": True}, progressbar=False)

def waic(idata):
    """WAIC a mano: lppd menos la varianza de la log-verosimilitud de cada punto."""
    ll = idata.log_likelihood["y"].values.reshape(-1, len(y))     # (muestras, observaciones)
    lppd = np.log(np.exp(ll).mean(axis=0)).sum()
    p_waic = ll.var(axis=0, ddof=1).sum()
    return lppd - p_waic, p_waic

modelos = {"solo temperatura": ajustar(False), "temperatura y ciclos": ajustar(True)}
for nombre, idata in modelos.items():
    print(f"\n== {nombre}")
    print(az.summary(idata, kind="stats", ci_prob=0.95, round_to=3))
    elpd_w, p_w = waic(idata)
    loo = az.loo(idata)
    print(f"WAIC: elpd {elpd_w:.2f}, p_waic {p_w:.2f}  |  LOO: elpd {loo.elpd:.2f} "
          f"(ee {loo.se:.2f}), p_loo {loo.p:.2f}")
    k = loo.pareto_k.values
    peores = np.argsort(k)[::-1][:3]
    print("k de Pareto más altos:", ", ".join(f"batería {i + 1}: {k[i]:.2f}" for i in peores))

print()
comp = az.compare(modelos, round_to=2)
print(comp[["rank", "elpd", "p", "elpd_diff", "dse", "weight"]])

fig, ejes = plt.subplots(1, 2, figsize=(10, 3.5), sharey=True)
for ax, (nombre, idata) in zip(ejes, modelos.items()):
    k = az.loo(idata).pareto_k.values
    ax.plot(np.arange(1, 31), k, "o")
    ax.axhline(0.7, color="C3", ls="--")
    ax.set_title(nombre)
    ax.set_xlabel("batería")
ejes[0].set_ylabel("k de Pareto")
plt.tight_layout()
plt.savefig("waic_loo.png", dpi=120)
plt.show()
```

2. Ejecútalo:

```
python waic_loo.py
```

3. Quita el `#` de la línea `# y[15] += 3` y vuelve a ejecutarlo.

**Qué observar:** los dos criterios ordenan igual. Solo con la temperatura, WAIC da elpd $-25{,}83$ con $p_{\text{waic}}=2{,}84$ y LOO $-25{,}90$ (error estándar 4,02) con $p_{\text{loo}}=2{,}91$; con temperatura y ciclos, $-22{,}03$ y $-22{,}15$ (4,08), con unos 4 parámetros efectivos. `az.compare` pone primero al de dos variables, con una diferencia de $-3{,}75$ y error estándar de la diferencia 2,29, y le da peso 1. Todas las $\hat k$ son menores que 0,5; las más altas son 0,45 (batería 16) y 0,48 (batería 9). Con la batería 16 tres horas arriba, su $\hat k$ sube a 1,61 en el primer modelo, el error estándar de LOO pasa a 15 y WAIC y LOO dejan de coincidir ($-45{,}96$ y $-47{,}34$): ArviZ avisa que hay $\hat k$ altas. Las versiones 1 de ArviZ ya no traen `az.waic`, por eso WAIC se calcula a mano en `waic()`. En Windows, si no hay un compilador de C, PyTensor avisa y muestrea más lento: unos 5 segundos por modelo.

## Comprobaciones predictivas posteriores: simular datos del modelo y compararlos con los reales

Todos los criterios anteriores comparan modelos entre sí; ninguno dice si el mejor es **bueno**. Para eso, se le pide al modelo que genere datos y se mira si se parecen a los reales. Es la idea de Rubin (1984) y de Gelman, Meng y Stern (1996).

**Definición 6.11** (comprobación predictiva posterior). Sea $T(y)$ un estadístico elegido para mirar un aspecto de los datos. Las **réplicas** $y^{\text{rep}}$ se simulan de la predictiva posterior, $p(y^{\text{rep}}\mid y)=\int p(y^{\text{rep}}\mid\theta)\,\pi(\theta\mid y)\,d\theta$: se toma $\theta^{(s)}$ de la posterior y un conjunto de datos completo con ese $\theta^{(s)}$. El **valor p predictivo posterior** es

$$
p_B=P\bigl(T(y^{\text{rep}})\ge T(y)\mid y\bigr).\tag{6.11}
$$

Un $p_B$ cercano a 0 o a 1 dice que, en el aspecto que mide $T$, los datos son raros para el modelo.

*Diagrama: **La Poisson frente a sus réplicas.** A la izquierda, cuántos días tuvieron 0 a 8 fallas, con el 90 % de esas cuentas en 4000 réplicas; a la derecha, el cociente varianza/media de las réplicas y el observado, 1,219, con $p_B=0{,}117$.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#06-diagrama-8))

Con la Poisson y las 60 fallas, $T=\text{varianza}/\text{media}$ da 1,219 en los datos y $p_B=0{,}117$ en la figura: una de cada nueve réplicas es tan sobredispersa como los datos. Los días sin fallas, 8 observados contra 7,3 en promedio, dan $p_B=0{,}44$; el máximo de 7, $p_B=0{,}32$. La Poisson pasa las tres comprobaciones, lo mismo que dijeron el factor de Bayes y LOO.

Dos cuidados. El estadístico se elige según lo que importa para la decisión: si la planta dimensiona repuestos por el peor día, el máximo; si planifica personal, los días sin fallas. Y como los datos se usan dos veces, para ajustar y para comparar, $p_B$ tiende a quedarse lejos de 0 y 1 más que un valor p clásico: es una herramienta para encontrar fallas, no un contraste con nivel 5 %. La versión con la previa, la comprobación predictiva previa, revisa la previa antes de ver los datos ([cap. 3](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html)).

> **Laboratorio interactivo: Comprobación predictiva: compara histogramas de datos simulados por el modelo con los observados**
>
> Cada réplica es un mes de 60 días simulado con un $\lambda$ de la posterior y 60 conteos de Poisson. Arriba, las cuentas de los datos en barras y las de veinte réplicas en puntos; abajo, el histograma del estadístico en mil réplicas con la línea del observado y el valor $p_B$. Cambia el estadístico y pide otra tanda. Luego elige «un mes con rachas»: datos sobredispersos simulados con semilla 2026, que la Poisson no reproduce.
>
> Cada réplica es un mes de 60 días simulado así: un λ de la posterior Gamma(5 + Σy, 2 + 60) y luego 60 conteos de Poisson con ese λ. Si los datos reales se ven raros entre las réplicas, el modelo no los explica.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#06-lab-3

## Promediar modelos en lugar de elegir uno

Elegir un modelo y olvidar los otros esconde una incertidumbre: la de cuál modelo es. Si interesa una cantidad $\Delta$, como las fallas de mañana, el **promedio bayesiano de modelos** (*Bayesian model averaging*) la predice con todos:

$$
p(\Delta\mid y)=\sum_{k}P(M_k\mid y)\,p(\Delta\mid y,M_k) .\tag{6.12}
$$

Es la regla de la probabilidad total aplicada al índice del modelo, nada más.

*Diagrama: **El promedio de los dos modelos de fallas.** La predictiva de la Poisson, la de la binomial negativa y su mezcla con pesos 0,712 y 0,288.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#06-diagrama-10))

Para las fallas, la Poisson da $P(\text{6 o más fallas mañana})=0{,}023$, la binomial negativa 0,043 y el promedio 0,028. Si un día de 6 fallas obliga a detener la línea, el promedio es la cifra honesta: incluye la posibilidad de que haya sobredispersión. Los pesos heredan la sensibilidad del factor de Bayes a la previa de $\kappa$. Por eso Yao, Vehtari, Simpson y Gelman (2018) proponen el **apilamiento** (*stacking*): pesos que maximizan la predicción LOO de la mezcla. Son los que reporta la columna `weight` de `az.compare`; en la práctica, 1 y 0 para las dos regresiones.

*Diagrama: **El flujo de trabajo bayesiano.** Modelo, previa, comprobación predictiva previa, ajuste, diagnóstico, comprobación predictiva posterior, comparación de modelos y decisión o promedio, con las flechas de regreso cuando algo falla.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#06-diagrama-7))

> **En la práctica.** **Comparar modelos en los programas de hoy.** ArviZ trae `az.loo`, `az.compare` (con pesos por apilamiento) y `az.plot_ppc`; en R, el paquete `loo` hace lo mismo para Stan y `brms`, y `bridgesampling` calcula verosimilitudes marginales con muestras. PyMC y Stan generan réplicas con `pm.sample_posterior_predictive` y el bloque `generated quantities`. Las plataformas de pruebas A/B que reportan «probabilidad de que B sea mejor» resuelven un problema de estimación, no de selección; las que reportan un factor de Bayes heredan su sensibilidad a la previa. En mantenimiento predictivo, elegir entre Poisson y binomial negativa para las fallas cambia el inventario de repuestos, y ahí se usa el promedio. El BIC sigue en todos los programas de regresión: `statsmodels` lo reporta junto al criterio de Akaike.

## Ejercicios

**Ejercicio 6.1** ★☆☆. Con $B_{01}=22{,}0$ a favor de la tasa nominal, ¿cuál es $P(M_0\mid y)$ si la jefatura le daba a priori solo 0,2 de probabilidad a que la tasa fuera la nominal?

**Pista.** Usa [(6.4)](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#eq:bay06-odds) con apuesta previa $0{,}2/0{,}8$.

**Solución.** La apuesta posterior es $22{,}0\cdot0{,}25=5{,}5$, así que $P(M_0\mid y)=5{,}5/6{,}5=0{,}846$. Con la previa de la fábrica, $B_{01}=1{,}59$ da apuesta $0{,}40$ y $P(M_0\mid y)=0{,}284$.

**Ejercicio 6.2** ★☆☆. Comprueba con la previa uniforme que la probabilidad previa predictiva de «2 defectuosas en 50» es $1/51$, y explica por qué es la misma para cualquier número de defectuosas.

**Pista.** $\int_0^1\binom{50}{k}p^k(1-p)^{50-k}\,dp=\binom{50}{k}B(k+1,51-k)$.

**Solución.** $\binom{50}{k}\frac{k!\,(50-k)!}{51!}=\frac{50!}{k!(50-k)!}\cdot\frac{k!(50-k)!}{51\cdot50!}=\frac1{51}$. No depende de $k$: la previa uniforme de $p$ da una predictiva uniforme sobre los 51 resultados posibles. Por eso, frente a $p=0{,}03$, que le da 0,2555 a $k=2$, la uniforme pierde ese lote por un factor de 13.

**Ejercicio 6.3** ★★☆. Con $z=1{,}96$ y la normal de [Proposición 6.6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#bay06-lindley), ¿para qué valores de $r=n\tau^2/\sigma^2$ el factor $B_{01}$ es mayor que 1, es decir, favorece a la nula aunque el valor p sea 0,05?

**Pista.** Resuelve $\tfrac12\log(1+r)=\tfrac{z^2}{2}\,\tfrac{r}{1+r}$ numéricamente; la función $g(r)$ de la demostración es negativa entre 0 y una raíz $r^*$.

**Solución.** $g(0)=0$, $g$ baja hasta su mínimo en $r=z^2-1=2{,}84$ y luego crece. La raíz positiva de $(1+r)\log(1+r)=3{,}8416\,r$ es $r^*=41{,}6$: para $r>41{,}6$, es decir, una previa con desviación más de $\sqrt{41{,}6}\approx6{,}4$ veces el error estándar de $\bar y$, el factor favorece a $H_0$.

**Ejercicio 6.4** ★★☆. Sea $M_0:p=p_0$ un caso particular de $M_1:p\sim\pi_1$. Demuestra la **razón de Savage-Dickey**, $B_{01}=\pi_1(p_0\mid y)/\pi_1(p_0)$: el factor de Bayes es cuánto subió (o bajó) la densidad de $p_0$ al ver los datos. Úsala para recalcular el 1,59 y el 22,0 de la fábrica.

**Pista.** Escribe Bayes para $M_1$ evaluado en $p=p_0$ y despeja $m_1$.

**Solución.** $M_0$ no tiene parámetros libres, así que $m_0=p(y\mid p_0)$. En $M_1$, Bayes en el punto $p_0$ dice $\pi_1(p_0\mid y)=p(y\mid p_0)\,\pi_1(p_0)/m_1$, de donde $m_1=p(y\mid p_0)\,\pi_1(p_0)/\pi_1(p_0\mid y)$ y $B_{01}=m_0/m_1=\pi_1(p_0\mid y)/\pi_1(p_0)$. Con Beta(3, 97), la posterior Beta(15, 385) vale 36,19 en 0,03 y la previa, 22,75: el cociente es 1,59. Con la uniforme, la previa vale 1 y la posterior Beta(13, 289) vale 22,0 en 0,03: ese es el factor.

**Ejercicio 6.5** ★★☆. Para las fallas, la log-verosimilitud máxima de la Poisson es $-108{,}150$ y la de la binomial negativa, con dos parámetros, $-107{,}642$. Calcula los BIC y los criterios de información de Akaike (AIC, *Akaike information criterion*), y di qué ordenan.

**Pista.** $\text{AIC}=-2\log L+2d$, $\text{BIC}=-2\log L+d\log60$, con $\log60=4{,}094$.

**Solución.** Poisson: BIC $216{,}30+4{,}09=220{,}39$, AIC $218{,}30$. Binomial negativa: BIC $215{,}28+8{,}19=223{,}47$, AIC $219{,}28$. Los dos prefieren la Poisson; el BIC con más fuerza, porque cobra $\log60\approx4{,}1$ por parámetro y el AIC, 2. El AIC apunta a la predicción, como WAIC y LOO, que casi empataron.

**Ejercicio 6.6** ★★☆. Explica por qué $p_{\text{waic}}$ de la Poisson para las fallas, 1,18, se parece al número de parámetros, y por qué el de la binomial negativa, 1,43, no llega a 2.

**Pista.** Piensa en cuánto se mueve la log-verosimilitud de cada punto al recorrer la posterior, y en qué tan concentrada está la posterior de $\kappa$ cerca de 0.

**Solución.** En modelos regulares con muchos datos, $p_{\text{waic}}$ se acerca a la dimensión, y la Poisson tiene uno. En la binomial negativa, la previa y los datos empujan a $\kappa$ hacia valores chicos (mediana 0,134), donde el modelo se parece a la Poisson y la log-verosimilitud cambia poco con $\kappa$: el segundo parámetro está «medio usado».

**Ejercicio 6.7** ★★★. Demuestra que en el modelo normal con varianza conocida y previa plana sobre la media, $p_D$ del DIC es exactamente 1.

**Pista.** La posterior es $N(\bar y,\sigma^2/n)$ y $\log p(y\mid\theta)=c-\tfrac{1}{2\sigma^2}\sum(y_i-\theta)^2$.

**Solución.** $\sum(y_i-\theta)^2=\sum(y_i-\bar y)^2+n(\bar y-\theta)^2$, así que $\log p(y\mid\theta)=c'-\tfrac{n}{2\sigma^2}(\theta-\bar y)^2$. Con $\bar\theta=\bar y$, $\log p(y\mid\bar\theta)=c'$, y $E\log p(y\mid\theta)=c'-\tfrac{n}{2\sigma^2}\cdot\tfrac{\sigma^2}{n}=c'-\tfrac12$. Entonces $p_D=2\cdot\tfrac12=1$.

**Ejercicio 6.8** ★★★. Con la previa de la fábrica, ¿cuántas defectuosas en 300 harían falta para que $B_{01}$ bajara de $1/20$, evidencia fuerte contra la tasa nominal? Compáralo con el valor p binomial en ese punto.

**Pista.** Usa el laboratorio 1 o calcula $\log B_{01}(y)=\log\text{Bin}(y;300,0{,}03)-\log\text{BetaBin}(y;300,3,97)$ para $y=18,19,\dots$

**Solución.** Con 19 defectuosas, $B_{01}=0{,}086$; con 20, $0{,}045$, ya por debajo de $1/20$. En $y=20$ el valor p bilateral es 0,00097: para que el factor de Bayes hable fuerte contra la nula, hace falta un valor p de una milésima, no de 0,05. Con 17 defectuosas el valor p ya es 0,016 y el factor, 0,26, apenas positivo para $M_1$.

## Con la IA

### Prompt para la IA: ¿Qué pregunta contesta mi criterio?

```
Te voy a pasar dos modelos que ajusté a los mismos datos y los números que obtuve (factor de Bayes, BIC, WAIC, LOO con sus errores estándar y los k de Pareto). Dime qué pregunta contesta cada número, si alguno es sensible a la previa y cómo, si la diferencia de LOO es grande frente a su error estándar y qué comprobación predictiva posterior me recomiendas para ver si el mejor modelo es además bueno.
```

### Prompt para la IA: Revisa mi deducción del BIC

```
Te voy a pasar mi deducción del BIC a partir de la aproximación de Laplace de la verosimilitud marginal. Revisa que el orden de cada término esté justificado (la distancia entre la moda y el estimador de máxima verosimilitud, el determinante del hessiano, el término de la previa) y señala el primer paso donde algo falla, sin darme la deducción completa.
```

## La idea clave

La verosimilitud marginal de un modelo es la probabilidad que le dio a los datos antes de verlos, y se descompone en las predicciones que hizo dato a dato. El factor de Bayes compara dos de esas predicciones y, por la apuesta previa, da la probabilidad posterior de cada modelo. Castiga solo la complejidad, porque un modelo flexible reparte su probabilidad entre más resultados, pero depende de la previa de los parámetros extra, y con previas difusas lleva a la paradoja de Lindley. El BIC lo aproxima sin previa, con error de orden 1. DIC, WAIC y LOO estiman otra cosa: cómo predecirá el modelo datos nuevos; LOO con PSIS señala con su $\hat k$ los datos influyentes. Las comprobaciones predictivas posteriores dicen si el modelo elegido reproduce los datos, y el promedio de modelos evita apostar todo a uno. **Un modelo bueno es uno que predice bien datos que no ha visto, y la verosimilitud marginal mide exactamente eso.**

## Pruébate

### Pruébate

- **¿Qué mide la verosimilitud marginal de un modelo?**
  Respuesta: La probabilidad que el modelo, con su previa, le daba a los datos observados antes de verlos; equivale al producto de sus predicciones dato a dato.
- **¿Qué parte de la apuesta posterior entre dos modelos ponen los datos?**
  Respuesta: El factor de Bayes; la apuesta previa la pone quien decide.
- **¿Por qué no se puede usar una previa impropia para un parámetro que solo está en uno de los modelos?**
  Respuesta: Porque la constante arbitraria de la previa multiplica la evidencia de ese modelo y el factor de Bayes queda indeterminado.
- **¿Qué le pasa al factor de Bayes de la media normal si la previa de la alternativa se hace muy ancha con el valor p fijo?**
  Respuesta: Crece sin límite a favor de la nula: la paradoja de Lindley.
- **¿Cuánto cuesta cada parámetro libre en el BIC?**
  Respuesta: $\log n$ en la escala de $-2\log$, es decir, $\tfrac12\log n$ en la de la log-evidencia.
- **¿Qué indica un $\hat k$ de Pareto mayor que 0,7 en LOO?**
  Respuesta: Que la estimación por PSIS de la predictiva de ese dato no es confiable; el dato es influyente y conviene reajustar sin él.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es la razón de densidades de Savage-Dickey y en qué condiciones da el factor de Bayes para modelos anidados?
   Pista: busca «Savage-Dickey density ratio Bayes factor nested models».
2. ¿Qué son los factores de Bayes intrínsecos y fraccionales, y qué problema de las previas impropias intentan resolver?
   Pista: busca «intrinsic Bayes factor Berger Pericchi 1996» y «fractional Bayes factor O'Hagan».
3. ¿Qué propusieron Benjamin y otros 72 autores en 2017 al pedir bajar el umbral de significancia a 0,005, y qué tiene que ver con el mínimo del factor de Bayes?
   Pista: busca «redefine statistical significance 0.005 Bayes factor bound».
4. ¿Cómo se calcula una verosimilitud marginal a partir de muestras de Monte Carlo por cadenas de Markov (MCMC, *Markov chain Monte Carlo*) con el muestreo puente (*bridge sampling*)?
   Pista: busca «bridge sampling marginal likelihood Meng Wong».
5. ¿Qué es la validación cruzada dejando un grupo fuera (*leave-future-out*, *leave-one-group-out*) y cuándo es la correcta en series de tiempo o en modelos jerárquicos?
   Pista: busca «leave-future-out cross-validation Bürkner Gabry Vehtari».

## Para saber más

### Para saber más

- [Bayes factor](https://en.wikipedia.org/wiki/Bayes_factor) · el factor de Bayes y la escala de Kass y Raftery, en inglés
- [Lindley's paradox](https://en.wikipedia.org/wiki/Lindley%27s_paradox) · la paradoja con un ejemplo numérico, en inglés
- [Bayesian information criterion](https://en.wikipedia.org/wiki/Bayesian_information_criterion) · el BIC y su relación con el factor de Bayes, en inglés
- [Practical Bayesian model evaluation using leave-one-out cross-validation and WAIC (Vehtari, Gelman y Gabry, 2017)](https://arxiv.org/abs/1507.04544) · el artículo de LOO con PSIS y el diagnóstico k, en inglés
- [Cross-validation FAQ (Vehtari)](https://users.aalto.fi/~ave/CV-FAQ.html) · preguntas frecuentes sobre LOO, sus errores estándar y los k altos, en inglés
- [Bayesian workflow (Gelman y otros, 2020)](https://arxiv.org/abs/2011.01808) · el flujo de trabajo bayesiano completo, con las comprobaciones predictivas, en inglés
