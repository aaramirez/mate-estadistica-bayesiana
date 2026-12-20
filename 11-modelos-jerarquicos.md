---
titulo: "Modelos jerárquicos y Bayes empírico"
curso: "Estadística bayesiana"
posicion: "Capítulo 11 de 13"
url: https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
---

# Modelos jerárquicos y Bayes empírico

*La planta 3 de la fábrica probó 3 celdas y ninguna salió defectuosa. ¿Su tasa de falla es 0? Sola, su intervalo creíble va de 0,6 % a 60 %. Junto con las otras diecinueve plantas, que en total tienen 120 defectuosas en 2613 celdas, su estimación es 4,6 %, entre 2,3 % y 7,6 %. Un modelo jerárquico pone a las veinte plantas bajo una distribución común cuya dispersión se estima con los datos: las plantas chicas se acercan a la media de todas y las grandes casi no se mueven. Este capítulo arma ese modelo, demuestra la contracción como promedio ponderado por precisiones, resuelve las ocho escuelas de Rubin, explica por qué el muestreador diverge en el embudo de Neal y cómo lo arregla la parametrización no centrada, y compara con el Bayes empírico, que estima la previa con los mismos datos.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html.

El material de Matemática está en proceso de curado: puede tener errores.

El [cap. 4](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html) estimó la tasa de cada planta con una previa beta común ajustada con los datos y encontró, en la paradoja de Stein, que estimar muchas medias a la vez conviene más que estimar cada una sola. Aquí esa previa común deja de fijarse y pasa a ser parte del modelo, con sus propios parámetros y su propia previa. La versión clásica, con efectos aleatorios, **REML** (*restricted maximum likelihood*, máxima verosimilitud restringida) y **BLUP** (*best linear unbiased predictor*, el mejor predictor lineal insesgado), está en [Modelos lineales, cap. 12](https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html).

## Tres opciones: un modelo por grupo, un solo modelo o un modelo jerárquico

> **Imagínalo así.** Un restaurante nuevo tiene tres reseñas, todas de cinco estrellas; otro tiene trescientas con un promedio de 4,1. ¿Cuál es mejor? Nadie cree que el nuevo sea perfecto: con tres reseñas, uno supone que es más o menos como los restaurantes de la zona, un poco mejor quizás. Con trescientas, el promedio del restaurante habla por sí solo. Esa intuición, prestarle al que tiene pocos datos la información de los demás en proporción a lo poco que sabe de sí mismo, es un modelo jerárquico.

**Observación 11.1** (La fábrica). Celdas Ejemplo tiene veinte plantas (datos ficticios de `celdas.py`, semilla 2026). Cada una probó un número distinto de celdas, de 3 a 500, y encontró $y_j$ defectuosas: en total 120 de 2613, una proporción agrupada de 0,0459. La planta 3 probó 3 celdas y no halló ninguna defectuosa; la planta 13, la problemática, halló 24 en 300 (0,080); la 15, 2 en 20 (0,10). Como los datos son simulados, se conocen las tasas verdaderas de cada planta, que solo se usan para medir errores.

Hay tres maneras de estimar la tasa $p_j$ de cada planta.

**Sin agrupar** (*no pooling*): un modelo por planta, $y_j\sim\text{Binomial}(n_j,p_j)$ con previas independientes. Con previa uniforme, la planta 3 tiene posterior $\text{Beta}(1,4)$, con intervalo del 95 % (0,0063; 0,6024): honesto, e inútil. Y la planta 15, con 2 de 20, queda en 0,10, el doble que la fábrica, con un intervalo que va de 0,03 a 0,30.

**Todo agrupado** (*complete pooling*): un solo $p$ para todas, 0,0459. Ignora que la planta 13 parece distinta.

**Jerárquico** (*partial pooling*, agrupamiento parcial): cada planta tiene su $p_j$, pero los veinte vienen de una distribución común cuya dispersión se estima. Si las plantas resultan parecidas, el modelo se acerca al agrupado; si resultan distintas, al sin agrupar. Lo decide la evidencia.

*Diagrama: **Las veinte plantas, cada una sola.** Ordenadas por celdas probadas, de 3 a 500, cada planta con su proporción de defectuosas y su intervalo creíble del 95 % con previa uniforme. La línea vertical es la proporción agrupada, 0,0459. Los intervalos de las plantas chicas son enormes (el de la planta 3 llega a 0,60); solo el de la planta 13 queda casi entero a la derecha de la línea.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#11-diagrama-1))

¿Cuándo tiene sentido el jerárquico? Cuando las plantas son **intercambiables** (*exchangeable*) en el sentido del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html): antes de ver los datos no hay razón para esperar que una tenga más fallas que otra en una dirección conocida. El teorema de De Finetti dice entonces que las $p_j$ se comportan como extraídas, independientes, de una distribución común desconocida. El modelo jerárquico es esa representación con la distribución común parametrizada. Si se sabe algo que distingue a las plantas (la antigüedad de la línea, el proveedor del cátodo), eso entra como covariable y la intercambiabilidad se pide condicionada a ella.

*Diagrama: **¿Agrupar, no agrupar o jerárquico?** Si los grupos no son intercambiables, modelos separados o covariables. Si lo son y tienen pocos datos o muy desiguales, el jerárquico; si todos tienen muchísimos, las tres opciones coinciden. Los dos extremos son casos del jerárquico: $\tau\to0$ es agruparlo todo y $\tau\to\infty$, no agrupar nada.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#11-diagrama-2))

> **Laboratorio interactivo: Tres opciones lado a lado: sin agrupar, todo agrupado y jerárquico, con el error de cada una frente a tasas verdaderas simuladas con semilla**
>
> Las veinte plantas, ordenadas por celdas probadas, con su tasa verdadera (la raya), la estimación sin agrupar, la agrupada y la jerárquica. La lectura da el error cuadrático medio de cada una contra la verdad. Con los datos de la fábrica son 0,0181, 0,0193 y 0,0164. «Otra semilla» saca nuevos conteos con las mismas tasas verdaderas; «Repetir con 50 semillas» acumula el promedio. Mira en qué plantas falla cada opción: la cruda en las chicas, la agrupada en la 13.
>
> Las tasas verdaderas son las de la simulación de celdas.py. «Otra semilla» saca nuevos conteos y_j ~ Binomial(n_j, p_j) con esas tasas y vuelve a estimar. Sin agrupar: y_j/n_j. Agrupado: Σy/Σn. Jerárquico: media posterior del logit-normal con μ ~ N(−3,5; 1²) y τ ~ seminormal(1), en malla.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#11-lab-3

## Hiperparámetros e hiperprevias

**Definición 11.2** (modelo jerárquico). Un **modelo jerárquico** (*hierarchical model*) de dos niveles tiene datos $y_j$ de $J$ grupos, parámetros de grupo $\theta_j$ e **hiperparámetros** (*hyperparameters*) $\phi$, con

$$
y_j\mid\theta_j\sim p(y_j\mid\theta_j),\qquad \theta_j\mid\phi\overset{\text{iid}}\sim p(\theta\mid\phi),\qquad \phi\sim\pi(\phi),\tag{11.1}
$$

todos condicionalmente independientes. La distribución $\pi(\phi)$ es la **hiperprevia** (*hyperprior*). La posterior conjunta es $\pi(\theta,\phi\mid y)\propto\pi(\phi)\prod_jp(\theta_j\mid\phi)\,p(y_j\mid\theta_j)$.

Para las plantas, el nivel de grupo es el logit de la tasa: $\theta_j=\operatorname{logit}p_j\sim N(\mu,\tau^2)$. El hiperparámetro $\mu$ es el logit de la tasa típica y $\tau$, la desviación entre plantas en la escala logit. Las hiperprevias: $\mu\sim N(-3{,}5;\ 1^2)$, centrada en $\operatorname{logit}0{,}03\approx-3{,}48$ porque «la experiencia dice 3 %», y $\tau\sim$ seminormal de escala 1. Con $\tau=1$, la mitad de las plantas tendría momios entre 0,5 y 2 veces los típicos: es un techo generoso.

*Diagrama: **Grafo de placas** (*plate diagram*) **del modelo de las plantas.** Los hiperparámetros $\mu$ y $\tau$ apuntan al logit $\theta_j$ de cada planta, que junto con las celdas probadas $n_j$ apunta a las defectuosas $y_j$. La placa repite el bloque para $j=1,\dots,20$. Los círculos son desconocidos; el lleno, observado; el cuadro, fijo.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#11-diagrama-3))

**Proposición 11.3** (la posterior de los hiperparámetros y la de cada grupo). En el modelo [(11.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#eq:bay11-jer), (a) la posterior marginal de $\phi$ es

$$
\pi(\phi\mid y)\propto\pi(\phi)\prod_{j=1}^Jp(y_j\mid\phi),\qquad p(y_j\mid\phi)=\int p(y_j\mid\theta)\,p(\theta\mid\phi)\,d\theta;\tag{11.2}
$$

(b) dado $\phi$, los $\theta_j$ son independientes a posteriori, y cada uno depende solo de su $y_j$: $\pi(\theta_j\mid\phi,y)\propto p(\theta_j\mid\phi)\,p(y_j\mid\theta_j)$.

**Demostración · [Proposición 11.3](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#bay11-marginal).** (a) Integra la posterior conjunta en $\theta=(\theta_1,\dots,\theta_J)$: como el integrando es un producto de factores que dependen cada uno de un solo $\theta_j$, la integral múltiple es el producto de las integrales, $\int\prod_jp(\theta_j\mid\phi)p(y_j\mid\theta_j)\,d\theta=\prod_jp(y_j\mid\phi)$. (b) Divide la conjunta entre la marginal de (a): $\pi(\theta\mid\phi,y)=\prod_j\big[p(\theta_j\mid\phi)p(y_j\mid\theta_j)/p(y_j\mid\phi)\big]$, un producto de densidades en cada $\theta_j$. $\blacksquare$

∎

La proposición da el algoritmo de la malla que usan los laboratorios: se calcula $\pi(\mu,\tau\mid y)$ con [(11.2)](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#eq:bay11-marg) en una malla de $(\mu,\tau)$, haciendo veinte integrales de una dimensión por punto, y luego se promedia la posterior de cada planta sobre esa malla. Con dos hiperparámetros alcanza; con más, **MCMC** (*Markov chain Monte Carlo*) del [cap. 7](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html).

¿Y si no se quiere opinar sobre $\tau$? La previa «no informativa» de escala, $\pi(\tau)\propto1/\tau$, aquí es un error.

**Proposición 11.4** (la previa 1/τ da una posterior impropia). En el modelo de las plantas con $\mu$ con previa propia y $\pi(\tau)\propto1/\tau$ en $(0,\infty)$, la posterior de $\tau$ no es integrable.

**Demostración · [Proposición 11.4](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#bay11-impropia).** Sea $g(\tau)=\int\pi(\mu)\prod_jp(y_j\mid\mu,\tau)\,d\mu$, de modo que $\pi(\tau\mid y)\propto g(\tau)/\tau$. Cuando $\tau\to0$, la normal $N(\mu,\tau^2)$ se concentra en $\mu$ y, como la binomial es continua y acotada en $\theta$, $p(y_j\mid\mu,\tau)\to p(y_j\mid\theta=\mu)$. Como cada $p(y_j\mid\mu,\tau)$ es una probabilidad, el integrando de $g$ está acotado por $\pi(\mu)$, que es integrable, y por convergencia dominada $g(\tau)\to g(0)=\int\pi(\mu)\prod_jp(y_j\mid\mu)\,d\mu>0$. Entonces existe $\varepsilon>0$ con $g(\tau)\ge g(0)/2$ en $(0,\varepsilon)$, y $\int_0^\varepsilon g(\tau)/\tau\,d\tau\ge\frac{g(0)}2\int_0^\varepsilon\frac{d\tau}\tau=\infty$. $\blacksquare$

∎

La causa: los datos nunca descartan que las plantas sean idénticas ($\tau=0$ es siempre plausible), y $1/\tau$ pone masa infinita cerca de 0. Las alternativas son una previa uniforme en $\tau$ (propia a posteriori con $J\ge3$), una seminormal o una semi-Cauchy, como recomienda Gelman (2006).

**Ejemplo 11.5** (el jerárquico de las plantas en PyMC). En PyMC, el modelo se escribe en su forma no centrada (la sección «Parametrización centrada y no centrada» explica por qué):

```
with pm.Model() as jerarquico:
    mu = pm.Normal("mu", -3.5, 1)                 # logit de la tasa típica: la experiencia dice 3 %
    tau = pm.HalfNormal("tau", 1)                 # cuánto difieren las plantas, en logit
    z = pm.Normal("z", 0, 1, shape=20)
    p = pm.Deterministic("p", pm.math.invlogit(mu + tau * z))
    pm.Binomial("y", n=d["celdas"].values, p=p, observed=d["defectuosas"].values)
    idata = pm.sample(draws=1000, tune=1000, chains=4, cores=1, random_seed=2026, target_accept=0.95)
```

En 12 segundos y sin divergencias da $\mu$ con media $-3{,}07$, 95 % $(-3{,}3;\,-2{,}8)$, es decir, una tasa típica de 4,4 %, y $\tau$ con media 0,235, 95 % (0,015; 0,56). La malla de los laboratorios da lo mismo: $-3{,}074$ y 0,236. Las plantas: la 3 queda en 0,0457 (0,024; 0,076), la 13 en 0,0595 (0,041; 0,089) y la 15 en 0,049 (0,028; 0,084); la malla da 0,0455, 0,0593 y 0,0490.

*Diagrama: **La posterior de $\tau$.** La previa seminormal, casi plana en este rango, y la posterior de $\tau$ en la malla, con media 0,24 y el 95 % entre 0,015 y 0,56. La raya marca el $\hat\tau=0{,}18$ de Bayes empírico. Debajo, qué significa cada $\tau$ en tasas: con $\tau=0{,}23$, el 95 % de las plantas tendría su tasa entre 2,9 % y 6,8 %.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#11-diagrama-4))

## Contracción parcial: los grupos pequeños se acercan a la media común

El caso normal hace visible el mecanismo, y es el de las ocho escuelas.

**Teorema 11.6** (contracción en el modelo normal jerárquico). Si $y_j\mid\theta_j\sim N(\theta_j,\sigma_j^2)$ con $\sigma_j$ conocida y $\theta_j\mid\mu,\tau\sim N(\mu,\tau^2)$, entonces

$$
\theta_j\mid y_j,\mu,\tau\sim N\big(B_j\mu+(1-B_j)\,y_j,\ (1-B_j)\,\sigma_j^2\big),\qquad B_j=\frac{\sigma_j^2}{\sigma_j^2+\tau^2}=\frac{1/\tau^2}{1/\sigma_j^2+1/\tau^2}.\tag{11.3}
$$

La media posterior es el promedio de $y_j$ y $\mu$ ponderado por sus precisiones, y $B_j$ es el **factor de contracción** (*shrinkage factor*).

La idea: es la normal-normal del [cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html) con $\mu$ y $\tau^2$ en el papel de la previa.

**Demostración · [Teorema 11.6](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#bay11-contraccion).** Por la proposición [Proposición 11.3](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#bay11-marginal), $\pi(\theta_j\mid y_j,\mu,\tau)\propto\exp\{-(y_j-\theta_j)^2/(2\sigma_j^2)-(\theta_j-\mu)^2/(2\tau^2)\}$. Con $a=1/\sigma_j^2+1/\tau^2$ y $b=y_j/\sigma_j^2+\mu/\tau^2$, el exponente es $-\frac a2\theta_j^2+b\theta_j+\text{cte}=-\frac a2(\theta_j-b/a)^2+\text{cte}$, al completar el cuadrado. Es una normal de media $b/a$ y varianza $1/a$. Como $\frac{1/\tau^2}{a}=B_j$ y $\frac{1/\sigma_j^2}{a}=1-B_j$, la media es $B_j\mu+(1-B_j)y_j$; y $1/a=\frac{\sigma_j^2\tau^2}{\sigma_j^2+\tau^2}=(1-B_j)\sigma_j^2$. $\blacksquare$

∎

**Corolario 11.7** (la marginal de cada grupo). En el mismo modelo, $y_j\mid\mu,\tau\sim N(\mu,\ \sigma_j^2+\tau^2)$, independientes entre grupos.

**Demostración · [Corolario 11.7](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#bay11-marg-normal).** $y_j=\theta_j+e_j$ con $\theta_j\sim N(\mu,\tau^2)$ y $e_j\sim N(0,\sigma_j^2)$ independientes, y la suma de normales independientes es normal con las medias y las varianzas sumadas. La independencia entre grupos viene de [Proposición 11.3](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#bay11-marginal). $\blacksquare$

∎

Las dos piezas explican la contracción: si $\sigma_j$ es grande (un grupo con pocos datos), $B_j$ se acerca a 1 y la estimación va casi entera a $\mu$; si $\tau$ es grande frente a $\sigma_j$, $B_j$ es chico y el grupo se queda con su $y_j$. Con $\tau=0$ todo se agrupa; con $\tau\to\infty$, nada.

La binomial con previa beta hace lo mismo con otras cuentas. Con $p_j\sim\text{Beta}(a,b)$ y media común $\bar m=a/(a+b)$,

$$
E(p_j\mid y_j,a,b)=\frac{a+y_j}{a+b+n_j}=B_j\,\bar m+(1-B_j)\frac{y_j}{n_j},\qquad B_j=\frac{a+b}{a+b+n_j},\tag{11.4}
$$

como se verifica multiplicando por $a+b+n_j$. El tamaño $a+b$ hace el papel de $\sigma_j^2/\tau^2$: es el número de celdas que vale la previa. Con la previa de Bayes empírico de la última sección, $a+b=727$: la planta 3 tiene $B=727/730=0{,}996$, la 13 tiene $B=727/1027=0{,}708$ y la 17, con 500 celdas, $B=0{,}593$.

*Diagrama: **La media posterior como promedio ponderado.** Para las plantas 3, 13 y 17, una barra de la proporción cruda a la media común 0,0458 y un punto en la estimación [(11.4)](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#eq:bay11-bb). La planta 3, con $B=0{,}996$, queda pegada a la media; la 13 recorre el 71 % del camino y la 17, el 59 %.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#11-diagrama-6))

*Diagrama: **Contracción parcial de las veinte plantas.** Arriba, la proporción cruda de cada planta; abajo, su media posterior jerárquica; una línea une las dos y el punto crece con las celdas probadas. Las chicas, como la 3 y la 15, viajan casi hasta la media común; las grandes apenas se mueven; la 13 baja de 0,080 a 0,059 pero sigue siendo la más alta.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#11-diagrama-5))

> **Laboratorio interactivo: Tasas de falla en veinte fábricas: mueve la varianza entre fábricas y mira cada estimación deslizarse hacia la media común**
>
> Las veinte plantas de la fábrica: arriba su proporción cruda, abajo su estimación jerárquica con el $\tau$ que elijas, y $\mu$ fijado en el valor que hace más probable a los datos para ese $\tau$. Con $\tau=0$ todas caen en la agrupada; con $\tau=1{,}5$ casi cada una se queda en su cruda. La lectura dice cuánto camino recorre cada planta hacia la media común. La gráfica de abajo es la log-verosimilitud marginal en función de $\tau$: su máximo, $\hat\tau=0{,}18$, es el Bayes empírico.
>
> Para cada τ, μ se fija en el valor que hace más probable a los datos, μ̂(τ), y cada planta se estima con su media posterior E(p_j | y_j, μ̂, τ), calculada por cuadratura. Con τ = 0 todas las plantas son la misma; con τ grande cada una queda sola.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#11-lab-1

La contracción no es un truco para que los números se vean razonables: reduce el error. Con los datos de la fábrica, el error cuadrático medio contra las tasas verdaderas es 0,0181 sin agrupar, 0,0193 agrupado y 0,0164 jerárquico. Es la paradoja de Stein del [cap. 4](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html) vista desde el otro lado: James-Stein es un Bayes empírico normal.

> **Laboratorio interactivo: Juego de predicción: una fábrica con solo tres piezas probadas; apuesta cuánto se moverá su estimación hacia la media común y compruébalo**
>
> Elige una planta (por omisión, la 3: 0 defectuosas de 3) y mira lo que dice sola: su proporción cruda y su posterior con previa uniforme. La línea es la proporción de todas las plantas. Apuesta con el deslizador dónde quedará su media posterior en el modelo jerárquico y pulsa «Revelar»: aparece la posterior jerárquica, su media y qué porcentaje del camino recorrió, contra el que apostaste. Prueba después con la 13 y la 17.
>
> Antes de revelar ves lo que la planta dice sola (su proporción cruda y su posterior con previa uniforme) y la proporción de todas las plantas juntas. Apuesta con el deslizador dónde quedará su media posterior en el modelo jerárquico y luego revela.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#11-lab-5

## El ejemplo clásico de las ocho escuelas

Rubin (1981) analizó un experimento del Educational Testing Service: ocho escuelas secundarias probaron un programa de preparación para el examen de admisión universitaria SAT (*Scholastic Aptitude Test*), y en cada una se estimó el efecto en puntos con su error estándar.

| Escuela | A | B | C | D | E | F | G | H |
|---|---|---|---|---|---|---|---|---|
| Efecto estimado $y_j$ | 28 | 8 | −3 | 7 | −1 | 1 | 18 | 12 |
| Error estándar $\sigma_j$ | 15 | 10 | 16 | 11 | 9 | 11 | 10 | 18 |

Sin agrupar, la escuela A parece haber ganado 28 puntos. Agrupando todo, el efecto común ponderado por precisiones es 7,69 con error estándar 4,07. La prueba clásica de homogeneidad da $Q=\sum(y_j-7{,}69)^2/\sigma_j^2=4{,}71$ con 7 grados de libertad y $p=0{,}70$: nada contra la igualdad. ¿Quiere decir que el programa rindió lo mismo en las ocho? Tampoco: con errores tan grandes, los datos no pueden distinguir. El jerárquico normal $y_j\sim N(\theta_j,\sigma_j^2)$, $\theta_j\sim N(\mu,\tau^2)$ deja esa pregunta abierta y la contesta con una distribución para $\tau$.

**Proposición 11.8** (la posterior marginal de τ en el modelo normal). Con previa plana para $\mu$ y previa $\pi(\tau)$,

$$
\pi(\tau\mid y)\propto\pi(\tau)\,V_\mu^{1/2}\prod_{j=1}^J(\sigma_j^2+\tau^2)^{-1/2}\exp\Big(-\frac{(y_j-\hat\mu)^2}{2(\sigma_j^2+\tau^2)}\Big),\tag{11.5}
$$

donde $\hat\mu=\sum_jy_jw_j/\sum_jw_j$, $w_j=1/(\sigma_j^2+\tau^2)$ y $V_\mu=1/\sum_jw_j$. Además, $\mu\mid\tau,y\sim N(\hat\mu,V_\mu)$.

**Demostración · [Proposición 11.8](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#bay11-ptau).** Por el corolario [Corolario 11.7](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#bay11-marg-normal), $p(y\mid\mu,\tau)=\prod_j(2\pi)^{-1/2}w_j^{1/2}\exp\{-w_j(y_j-\mu)^2/2\}$. Desarrolla $\sum_jw_j(y_j-\mu)^2=\sum_jw_j(y_j-\hat\mu)^2+(\mu-\hat\mu)^2\sum_jw_j$: el término cruzado es $2(\hat\mu-\mu)\sum_jw_j(y_j-\hat\mu)=0$ por la definición de $\hat\mu$. Como función de $\mu$, lo que queda es una normal de media $\hat\mu$ y varianza $V_\mu$, que es $\mu\mid\tau,y$. Su integral en $\mu$ vale $\sqrt{2\pi V_\mu}$. Así $p(y\mid\tau)=\int p(y\mid\mu,\tau)\,d\mu\propto V_\mu^{1/2}\prod_jw_j^{1/2}\exp\{-w_j(y_j-\hat\mu)^2/2\}$, y basta multiplicar por $\pi(\tau)$. $\blacksquare$

∎

Con previa uniforme en $\tau$, [(11.5)](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#eq:bay11-ptau) tiene su moda en $\tau=0$, pero no es un pico: decae despacio, con media 6,52, mediana 5,23 y el 95 % entre 0,24 y 20,5. La posterior de cada escuela se obtiene promediando [(11.3)](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#eq:bay11-contr) sobre esa distribución de $\tau$ (y la de $\mu$ dado $\tau$): la escuela A queda en 11,4 (desviación 8,3), la C en 6,1 y las demás entre 5 y 11. El análisis no dice que el programa fue igual en todas; dice que con estos datos no se puede afirmar que la A haya sido mucho mejor, y lo cuantifica.

*Diagrama: **Las ocho escuelas en función de $\tau$.** Arriba, $E(\theta_j\mid\tau,y)$ para $\tau$ de 0 a 30: las ocho líneas salen juntas de 7,7 y se abren hacia los efectos observados. Abajo, la posterior de $\tau$ con previa uniforme: la moda en 0 y casi toda la masa por debajo de 15, así que el resultado promedia la parte izquierda del abanico.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#11-diagrama-7))

*Diagrama: **Tres análisis de las ocho escuelas.** Para cada escuela, el efecto observado con ±2 errores estándar (sin agrupar) y la media posterior jerárquica con ±2 desviaciones; la línea vertical es la agrupada, 7,7. La escuela A pasa de 28 a 11,4 y la C, de −3 a 6,1.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#11-diagrama-8))

## Parametrización centrada y no centrada

El modelo de las ocho escuelas se puede escribir de dos maneras equivalentes.

**Definición 11.9** (parametrización centrada y no centrada). En la **parametrización centrada** (*centered parameterization*) se muestrean $\theta_j$, $\mu$ y $\tau$ con $\theta_j\sim N(\mu,\tau^2)$. En la **no centrada** (*non-centered parameterization*) se muestrean $z_j$, $\mu$ y $\tau$ con $z_j\sim N(0,1)$ y se define $\theta_j=\mu+\tau z_j$.

Las dos describen el mismo modelo, porque si $z\sim N(0,1)$ entonces $\mu+\tau z\sim N(\mu,\tau^2)$. Lo que cambia es la geometría. En la centrada, la desviación de $\theta_j$ alrededor de $\mu$ es $\tau$: cuando $\tau$ es grande, los $\theta_j$ se mueven mucho; cuando es chico, quedan apretados contra $\mu$. En el plano $(\theta_j,\log\tau)$, la región probable es un **embudo**: ancha arriba y con un cuello finísimo abajo. La curvatura de la log-densidad en la dirección de $\theta_j$ es $1/\tau^2$, que cambia en órdenes de magnitud a lo largo del embudo.

Neal (2003) lo aisló en un ejemplo sin datos, el **embudo de Neal** (*Neal's funnel*): $v\sim N(0,3^2)$ y nueve $x_k\mid v\sim N(0,e^v)$. Con $v=-6$, la desviación de las $x$ es $e^{-3}=0{,}05$; con $v=6$, $e^3=20$. El Monte Carlo hamiltoniano del [cap. 7](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html) usa un paso $\varepsilon$ fijo en cada trayectoria: el paso que sirve en la boca es enorme en el cuello, y ahí el integrador de salto de rana (*leapfrog*) se sale de la trayectoria y la energía se dispara. Eso es una **divergencia** (*divergent transition*): Stan, PyMC y NumPyro la reportan, y es una señal de que hay una región de la posterior que la cadena no está visitando. Achicar el paso ayuda poco y cuesta mucho. La no centrada convierte el embudo en una normal redonda en $(v,z)$, que el mismo paso recorre sin problemas; las $x$ se recuperan como $e^{v/2}z$. Betancourt y Girolami (2015) estudiaron esa geometría en modelos jerárquicos.

*Diagrama: **El embudo de Neal en sus dos parametrizaciones.** A la izquierda, $(x,v)$ centrada: muestras exactas sobre la región del 95 % de $x$ dado $v$, ancha arriba y con un cuello donde $|x|<0{,}1$. A la derecha, $(z,v)$ no centrada: una región redonda. Es el mismo modelo en otros ejes.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#11-diagrama-9))

> **Laboratorio interactivo: El embudo de Neal: compara cómo muestrean la parametrización centrada y la no centrada**
>
> El laboratorio corre 2000 iteraciones de Monte Carlo hamiltoniano con paso $\varepsilon$ fijo y $L$ pasos de salto de rana sobre el embudo de Neal de diez dimensiones (semilla 2026). A la izquierda, las muestras en $(x_1,v)$ con las divergencias marcadas; a la derecha, el histograma de $v$ contra su densidad exacta $N(0,9)$. En la centrada aparecen divergencias en el cuello y la cola izquierda de $v$ queda corta: la lectura compara $P(v<-3)$ simulada con la exacta, 0,159. Cambia a la no centrada con el mismo $\varepsilon$.
>
> El embudo de Neal (2003): v ~ N(0, 3²) y, dado v, nueve x_k ~ N(0, e^v). Es el mismo modelo que un jerárquico con log τ = v sin datos. Monte Carlo hamiltoniano con paso ε fijo, L pasos de salto de rana (leapfrog) y 2000 iteraciones. Una divergencia es una trayectoria cuya energía se dispara (error mayor que 1000) o deja de ser finita.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#11-lab-2

¿Cuál conviene? No hay una que gane siempre. La no centrada es mejor cuando los datos de cada grupo informan poco frente a la variación entre grupos ($\sigma_j$ grande frente a $\tau$), como en las ocho escuelas o en las plantas chicas; la centrada, cuando cada grupo tiene muchos datos, porque entonces la verosimilitud fija bien cada $\theta_j$ y es la no centrada la que acopla $z_j$ con $\tau$. En modelos grandes se elige grupo por grupo.

### Práctica (en la terminal): Las ocho escuelas en PyMC, centradas y no centradas

Vas a ajustar el mismo modelo jerárquico de las ocho escuelas en sus dos parametrizaciones y a contar las divergencias que reporta **NUTS** (*No-U-Turn Sampler*), el Monte Carlo hamiltoniano de PyMC. Trabaja en la carpeta `estadistica-bayesiana` del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html), con el entorno activado:

```
# Windows
cd $HOME\estadistica-bayesiana
.venv\Scripts\activate

# macOS y Linux
cd ~/estadistica-bayesiana
source .venv/bin/activate
```

1. Guarda este programa como `ocho_escuelas.py` en la carpeta. Usa la previa clásica del ejemplo de PyMC, $\mu\sim N(0,5^2)$ y $\tau\sim$ semi-Cauchy de escala 5.

```
"""Las ocho escuelas (Rubin, 1981) en PyMC: parametrización centrada y no centrada.

Uso: python ocho_escuelas.py   (en la carpeta estadistica-bayesiana)
"""
import time

import arviz as az
import matplotlib.pyplot as plt
import numpy as np
import pymc as pm

y = np.array([28, 8, -3, 7, -1, 1, 18, 12.0])      # efecto estimado en cada escuela
sigma = np.array([15, 10, 16, 11, 9, 11, 10, 18.0])  # su error estándar

with pm.Model() as centrada:
    mu = pm.Normal("mu", 0, 5)
    tau = pm.HalfCauchy("tau", 5)
    theta = pm.Normal("theta", mu, tau, shape=8)          # θ_j ~ N(μ, τ²) directamente
    pm.Normal("y", theta, sigma, observed=y)

with pm.Model() as no_centrada:
    mu = pm.Normal("mu", 0, 5)
    tau = pm.HalfCauchy("tau", 5)
    z = pm.Normal("z", 0, 1, shape=8)                     # z_j ~ N(0, 1)
    theta = pm.Deterministic("theta", mu + tau * z)       # θ_j = μ + τ z_j
    pm.Normal("y", theta, sigma, observed=y)

res = {}
for nombre, modelo in [("centrada", centrada), ("no centrada", no_centrada)]:
    t0 = time.time()
    with modelo:
        idata = pm.sample(draws=1000, tune=1000, chains=4, cores=1, random_seed=2026, target_accept=0.95,
                          progressbar=False)
    div = int(idata.sample_stats["diverging"].sum())
    print(f"\n== {nombre}: {time.time() - t0:.0f} s, {div} divergencias de 4000 muestras")
    print(az.summary(idata, var_names=["mu", "tau", "theta"], ci_prob=0.95))
    res[nombre] = idata

fig, ejes = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
for eje, (nombre, idata) in zip(ejes, res.items()):
    th0 = idata.posterior["theta"].values[..., 0].ravel()
    lt = np.log(idata.posterior["tau"].values.ravel())
    dv = idata.sample_stats["diverging"].values.ravel()
    eje.scatter(th0[~dv], lt[~dv], s=4, alpha=0.3, label="muestras")
    eje.scatter(th0[dv], lt[dv], s=12, color="red", label="divergencias")
    eje.set_title(f"{nombre}: {dv.sum()} divergencias")
    eje.set_xlabel("θ₁ (escuela A)")
ejes[0].set_ylabel("log τ")
ejes[0].legend()
plt.tight_layout()
plt.savefig("ocho_escuelas.png", dpi=120)
plt.show()
```

2. Ejecútalo:

```
python ocho_escuelas.py
```

**Qué observar:** aun con `target_accept=0.95`, la centrada reporta **75 divergencias** de 4000 muestras, con $\hat R=1{,}02$ y un tamaño efectivo de solo 142 para $\tau$; PyMC avisa que $\hat R$ pasa de 1,01. La no centrada, con el mismo paso de adaptación, tiene **0 divergencias**, $\hat R=1{,}00$ y un tamaño efectivo de 2244 para $\tau$. En la gráfica, las divergencias de la centrada se juntan abajo, donde $\log\tau$ es chico: el cuello del embudo. Las medias también difieren: la centrada da $\tau$ 3,8 y la no centrada 3,6, porque la centrada no entra al cuello y sesga $\tau$ hacia arriba. Con esta previa, la escuela A queda en 6,1 y $\mu$ en 4,4, más abajo que con la previa uniforme del texto, porque $N(0,5^2)$ tira de $\mu$ hacia 0. En Windows sin compilador de C, PyTensor avisa que usa Python puro: las dos corridas tardaron 17 y 6 segundos.

## Bayes empírico: estimar la previa con los datos

**Definición 11.10** (Bayes empírico). El **Bayes empírico** (*empirical Bayes*) paramétrico estima los hiperparámetros maximizando la verosimilitud marginal [(11.2)](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#eq:bay11-marg), $\hat\phi=\arg\max_\phi\prod_jp(y_j\mid\phi)$, y después usa $\pi(\theta_j\mid y_j,\hat\phi)$ como si $\hat\phi$ fuera conocida.

Para las plantas con previa beta, la marginal de cada planta es la beta-binomial,

$$
p(y_j\mid a,b)=\binom{n_j}{y_j}\frac{B(a+y_j,\ b+n_j-y_j)}{B(a,b)},
$$

y su máximo en $(a,b)$ es $\text{Beta}(33{,}32;\ 693{,}88)$: media 0,0458 y $a+b=727$, una previa que vale como 727 celdas. Es la previa del [cap. 4](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html). Por [(11.4)](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#eq:bay11-bb), las estimaciones son 0,0456 para la planta 3, 0,0558 para la 13 y 0,0473 para la 15. En la versión logit-normal, el máximo de la marginal está en $\hat\mu=-3{,}052$ y $\hat\tau=0{,}184$.

Las medias de Bayes empírico casi coinciden con las del jerárquico completo. La diferencia está en los intervalos: Bayes empírico trata a $\hat\tau$ como si se conociera, cuando con veinte plantas la posterior de $\tau$ va de 0,015 a 0,56. Los intervalos del 95 % de Bayes empírico beta-binomial miden en promedio 0,028; los del jerárquico completo, 0,044. Para la planta 3, 0,030 contra 0,053. Con las ocho escuelas es peor: el máximo de la marginal está en $\hat\tau=0$, y Bayes empírico agrupa todo y da a las ocho el mismo efecto con la incertidumbre de un solo grupo. El jerárquico completo integra sobre $\tau$ y no se queda atrapado en ese borde.

*Diagrama: **Bayes empírico frente al jerárquico completo.** Para cada planta, ordenadas por celdas probadas, el intervalo del 95 % de Bayes empírico beta-binomial, con la previa $\text{Beta}(33{,}32;\ 693{,}88)$ fijada con los datos, y el del jerárquico logit-normal, que integra la incertidumbre de $\mu$ y $\tau$. Los empíricos son más angostos: en promedio 0,028 contra 0,044.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#11-diagrama-10))

> **Laboratorio interactivo: Bayes empírico frente a jerárquico completo: compara los intervalos de cada fábrica y mira cuánta incertidumbre se pierde al fijar la previa con los datos**
>
> Las veinte plantas con dos intervalos del 95 % cada una: el de Bayes empírico y el del jerárquico completo. Elige la familia del Bayes empírico, beta-binomial con $\text{Beta}(33{,}32;\ 693{,}88)$ o logit-normal con $(\hat\mu,\hat\tau)$, y una planta para ver sus cifras. La lectura da el ancho medio de cada método y cuánto más angosto es el empírico. Fíjate en que las medias casi no cambian: lo que se pierde es la incertidumbre sobre cuánto se parecen las plantas.
>
> Bayes empírico estima la previa común con los mismos datos y la usa como si fuera conocida. El jerárquico completo le pone previa a μ y τ (N(−3,5; 1²) y seminormal(1)) y la integra: su intervalo suma la incertidumbre de no saber cuánto se parecen las plantas.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#11-lab-4

Bayes empírico sigue siendo útil. Con muchos grupos, $\hat\phi$ se estima bien y la pérdida es chica; es rápido y no exige MCMC. Robbins (1956) lo propuso, Efron y Morris (1975) lo hicieron famoso con los promedios de bateo del béisbol, y hoy está detrás del ajuste de tasas en muchas tablas de clasificación, de la estimación de tasas de clics en publicidad y del suavizado de tasas de enfermedad por municipio. Los BLUP de los modelos mixtos de [Modelos lineales](https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html) son la versión normal y lineal de la misma idea.

> **En la práctica.** **Jerárquicos en todas partes.** Las encuestas electorales estiman la intención de voto por estado o por municipio con **regresión multinivel y postestratificación** (*multilevel regression and poststratification*, MRP), que contrae los distritos con pocas encuestas hacia los parecidos. Los ensayos clínicos multicéntricos y los metaanálisis bayesianos combinan centros o estudios con un efecto común y una dispersión entre ellos, como las ocho escuelas. Las plataformas de pruebas A/B contraen los resultados por segmento. En manufactura, los modelos jerárquicos estiman tasas de falla por planta, por línea o por lote con muestras desiguales, y alimentan el control de calidad y la confiabilidad. En software, `bambi` escribe `"falla ~ (1|planta)"` con la sintaxis de `lme4`, `brms` hace lo mismo en R sobre Stan, y PyMC y NumPyro escriben el modelo a mano, casi siempre en su forma no centrada.

## Ejercicios

**Ejercicio 11.1** ★☆☆. Con la previa $\text{Beta}(33{,}32;\ 693{,}88)$, calcula la media posterior de una planta nueva que probara 100 celdas y encontrara 10 defectuosas, y su factor de contracción.

**Pista.** Usa [(11.4)](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#eq:bay11-bb) con $a+b=727{,}2$.

**Solución.** $E(p\mid y)=(33{,}32+10)/(727{,}2+100)=43{,}32/827{,}2=0{,}0524$. $B=727{,}2/827{,}2=0{,}879$: recorre el 88 % del camino de 0,10 a 0,0458.

**Ejercicio 11.2** ★☆☆. En las ocho escuelas, con $\tau=10$ y $\mu=8{,}13$, calcula $B_A$ y la media condicional de la escuela A.

**Pista.** $B_j=\sigma_j^2/(\sigma_j^2+\tau^2)$ con $\sigma_A=15$.

**Solución.** $B_A=225/325=0{,}692$ y $E(\theta_A\mid y,\mu,\tau)=0{,}692\cdot8{,}13+0{,}308\cdot28=5{,}63+8{,}62=14{,}2$.

**Ejercicio 11.3** ★★☆. Demuestra [(11.4)](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#eq:bay11-bb): que $\frac{a+y}{a+b+n}=B\frac{a}{a+b}+(1-B)\frac yn$ con $B=\frac{a+b}{a+b+n}$.

**Pista.** Calcula $1-B$ y multiplica cada término.

**Solución.** $1-B=\frac{n}{a+b+n}$. Entonces $B\frac a{a+b}=\frac{a}{a+b+n}$ y $(1-B)\frac yn=\frac{y}{a+b+n}$; su suma es $\frac{a+y}{a+b+n}$.

**Ejercicio 11.4** ★★☆. En el modelo normal jerárquico, demuestra que $\operatorname{Var}(\theta_j\mid y_j,\mu,\tau)$ es menor que $\sigma_j^2$ y que $\tau^2$, y explica qué significa.

**Pista.** Por [(11.3)](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#eq:bay11-contr), la varianza es $\sigma_j^2\tau^2/(\sigma_j^2+\tau^2)$.

**Solución.** $\frac{\sigma_j^2\tau^2}{\sigma_j^2+\tau^2}=\sigma_j^2\cdot\frac{\tau^2}{\sigma_j^2+\tau^2}<\sigma_j^2$ y, por simetría, $<\tau^2$. Las precisiones se suman: la posterior sabe más que el dato solo y más que la distribución común sola.

**Ejercicio 11.5** ★★☆. Escribe la verosimilitud marginal de las ocho escuelas con $\tau=0$ y demuestra que el $\hat\mu$ que la maximiza es la media ponderada 7,69.

**Pista.** Con $\tau=0$, $y_j\sim N(\mu,\sigma_j^2)$ por el corolario [Corolario 11.7](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#bay11-marg-normal).

**Solución.** $\log p(y\mid\mu,0)=-\frac12\sum_j(y_j-\mu)^2/\sigma_j^2+\text{cte}$. Derivando, $\sum_j(y_j-\mu)/\sigma_j^2=0$, de donde $\hat\mu=\sum_j(y_j/\sigma_j^2)/\sum_j(1/\sigma_j^2)$. Con los datos, $\sum1/\sigma_j^2=0{,}06034$ y $\sum y_j/\sigma_j^2=0{,}4641$, así que $\hat\mu=7{,}69$.

**Ejercicio 11.6** ★★☆. ¿Por qué en las ocho escuelas el Bayes empírico da $\hat\tau=0$? Relaciónalo con la prueba de homogeneidad, que da $Q=4{,}71$ con 7 grados de libertad.

**Pista.** Bajo $\tau=0$, $E(Q)=J-1=7$. Si los $y_j$ varían menos de lo que sus errores predicen, ¿qué $\tau$ explica mejor esa dispersión?

**Solución.** Con $\tau=0$, la dispersión esperada de los $y_j$ alrededor de $\mu$ es la de sus errores, y $Q$ debería rondar 7. Se observó 4,71: los efectos varían menos de lo que los errores solos ya explicarían. Ningún $\tau>0$ mejora eso, porque solo agrega varianza; la verosimilitud marginal crece al bajar $\tau$ y su máximo está en el borde, $\hat\tau=0$.

**Ejercicio 11.7** ★★★. Demuestra que con previa uniforme en $\tau$ sobre $(0,\infty)$ y $J\ge3$ la posterior [(11.5)](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#eq:bay11-ptau) es propia. Supón $\sigma_j\le\bar\sigma$ para todo $j$.

**Pista.** Acota cada factor para $\tau$ grande: $V_\mu^{1/2}\le(\bar\sigma^2+\tau^2)^{1/2}/\sqrt J$ y $(\sigma_j^2+\tau^2)^{-1/2}\le\tau^{-1}$. Cerca de 0 todo es continuo.

**Solución.** En $[0,1]$ la función de $\tau$ es continua y acotada: su integral es finita. Para $\tau\ge1$, $w_j\ge1/(\bar\sigma^2+\tau^2)$, así que $V_\mu=1/\sum w_j\le(\bar\sigma^2+\tau^2)/J$ y $V_\mu^{1/2}\le(\bar\sigma^2+\tau^2)^{1/2}/\sqrt J$. Cada factor $(\sigma_j^2+\tau^2)^{-1/2}\le\tau^{-1}$ y cada exponencial es $\le1$. El producto queda acotado por $C(\bar\sigma^2+\tau^2)^{1/2}\tau^{-J}\le C'\tau^{1-J}$, integrable en $[1,\infty)$ si $J-1>1$, es decir, si $J\ge3$.

**Ejercicio 11.8** ★★★. En la parametrización no centrada, calcula la densidad conjunta de $(z,\log\tau)$ a priori cuando $\log\tau\sim N(0,1)$ y $z\sim N(0,1)$ son independientes, y la de $(\theta-\mu,\log\tau)$ con $\theta-\mu=\tau z$. Muestra que la segunda tiene un factor $e^{-\log\tau}$ y explica por qué eso produce el embudo.

**Pista.** Cambio de variables $(z,u)\mapsto(x,u)=(e^uz,u)$ con $u=\log\tau$; el jacobiano de la inversa es $e^{-u}$.

**Solución.** La conjunta de $(z,u)$ es $\varphi(z)\varphi(u)$, el producto de normales estándar. Con $x=e^uz$, la inversa es $z=e^{-u}x$ y $|\partial z/\partial x|=e^{-u}$: la densidad de $(x,u)$ es $\varphi(e^{-u}x)\,e^{-u}\varphi(u)$. Para $u$ fijo, $x$ es normal con desviación $e^u$: cuando $u$ baja, la densidad se aprieta contra $x=0$ y crece como $e^{-u}$, el cuello del embudo; cuando sube, se ensancha. En $(z,u)$ no hay nada de eso: es una normal redonda.

## Con la IA

### Prompt para la IA: ¿Agrupo, no agrupo o jerárquico?

```
Te voy a describir mis datos: qué grupos tengo, cuántas observaciones hay en cada uno y qué sé que los distingue. Ayúdame a decidir si son intercambiables, qué covariables de grupo convendría agregar, qué hiperprevia razonable pondría sobre la dispersión entre grupos y si empezaría con la parametrización centrada o la no centrada. Escribe el modelo en PyMC o en la fórmula de Bambi.
```

### Prompt para la IA: Revisa mi cálculo de la contracción

```
Te voy a pasar mi deducción de la posterior de θ_j en el modelo normal jerárquico y del factor B_j = σ_j²/(σ_j² + τ²). Revisa cómo completé el cuadrado y cómo identifiqué la media y la varianza. Señala el primer error sin darme la deducción completa.
```

## La idea clave

Entre un modelo por grupo, que no le presta nada al que tiene pocos datos, y un solo modelo para todos, que borra las diferencias reales, el jerárquico pone a los grupos bajo una distribución común con una dispersión desconocida. La media posterior de cada grupo es un promedio de sus datos y de la media común ponderado por precisiones: la planta 3, con 3 celdas, va casi entera a la media; la 13, con 300, conserva buena parte de su exceso. La dispersión se estima con todos los datos, y el error total baja. El precio es computacional: el embudo de la parametrización centrada hace diverger al muestreador, y la no centrada lo endereza. El Bayes empírico fija la dispersión en su máximo y pierde la incertidumbre sobre ella; el jerárquico completo la integra. **Un modelo jerárquico deja que los datos decidan cuánto se parecen los grupos entre sí.**

## Pruébate

### Pruébate

- **¿Qué supuesto sobre los grupos justifica un modelo jerárquico?**
  Respuesta: Que son intercambiables: antes de ver los datos nada distingue a uno de otro en una dirección conocida.
- **¿Qué pasa con las estimaciones del jerárquico cuando $\tau\to0$ y cuando $\tau\to\infty$?**
  Respuesta: Con $\tau\to0$ todas van a la media común (todo agrupado); con $\tau\to\infty$ cada grupo se queda con su propio dato (sin agrupar).
- **¿Por qué la planta 3 se mueve casi el 100 % hacia la media y la 17 solo el 59 %?**
  Respuesta: Porque el factor de contracción $(a+b)/(a+b+n_j)$ depende de las celdas probadas: 3 frente a 500.
- **¿Por qué la previa $\pi(\tau)\propto1/\tau$ no sirve en un modelo jerárquico?**
  Respuesta: Porque los datos nunca descartan $\tau=0$ y esa previa pone masa infinita cerca de 0: la posterior es impropia.
- **¿Qué es una divergencia y qué indica?**
  Respuesta: Una trayectoria del integrador hamiltoniano cuya energía se dispara; indica una región de la posterior, como el cuello de un embudo, que la cadena no visita bien.
- **¿Qué pierde el Bayes empírico frente al jerárquico completo?**
  Respuesta: La incertidumbre sobre los hiperparámetros: sus intervalos son más angostos de lo que deberían.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es la regresión multinivel con postestratificación (MRP) y por qué funciona con encuestas no representativas?
   Pista: busca «multilevel regression and poststratification Xbox poll».
2. ¿Qué son la previa LKJ (de Lewandowski, Kurowicka y Joe) y la descomposición de Cholesky que se usan para matrices de correlación en jerárquicos con pendientes aleatorias?
   Pista: busca «LKJ prior correlation matrix hierarchical varying slopes».
3. ¿Qué hace el método de Efron y Morris con los promedios de bateo y cómo se relaciona con el estimador de James-Stein?
   Pista: busca «Efron Morris 1975 baseball batting averages empirical Bayes».
4. ¿Qué es la previa penalizada por complejidad (PC prior) para la desviación de un efecto aleatorio?
   Pista: busca «penalised complexity priors Simpson Rue».
5. ¿Qué es la reparametrización parcialmente no centrada y cómo se elige su grado?
   Pista: busca «partially non-centered parameterization hierarchical models Papaspiliopoulos».

## Para saber más

### Para saber más

- [Bayesian hierarchical modeling](https://en.wikipedia.org/wiki/Bayesian_hierarchical_modeling) · el modelo jerárquico bayesiano, en inglés
- [Empirical Bayes method](https://en.wikipedia.org/wiki/Empirical_Bayes_method) · el Bayes empírico, en inglés
- [Diagnosing biased inference with divergences](https://www.pymc.io/projects/examples/en/latest/diagnostics_and_criticism/Diagnosing_biased_Inference_with_Divergences.html) · las ocho escuelas en PyMC, centradas y no centradas, en inglés
- [Hamiltonian Monte Carlo for hierarchical models](https://arxiv.org/abs/1312.0906) · Betancourt y Girolami, sobre el embudo y la parametrización no centrada, en inglés
- [Slice sampling](https://arxiv.org/abs/physics/0009028) · Neal (2003), donde aparece el embudo, en inglés
- [Prior distributions for variance parameters in hierarchical models](http://www.stat.columbia.edu/~gelman/research/published/taumain.pdf) · Gelman (2006), sobre las previas de τ, en inglés
- [Stan User's Guide: reparameterization](https://mc-stan.org/docs/stan-users-guide/efficiency-tuning.html) · la parametrización no centrada en Stan, en inglés
