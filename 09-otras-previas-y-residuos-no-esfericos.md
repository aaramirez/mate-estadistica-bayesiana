---
titulo: "El modelo lineal con otras previas y con residuos no esféricos"
curso: "Estadística bayesiana"
posicion: "Capítulo 09 de 13"
url: https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
---

# El modelo lineal con otras previas y con residuos no esféricos

*La regresión del capítulo anterior tenía dos comodidades: una previa conjugada y errores normales, independientes y de varianza constante. Este capítulo las quita una por una con las mismas 30 baterías. Una previa independiente de la varianza se resuelve con un muestreador de Gibbs por bloques; ridge y lasso resultan ser la moda posterior con previa normal y de Laplace; la punta y losa y la herradura separan los regresores que importan de tres columnas de ruido; una batería con 2,5 h de menos pesa 0,15 en un modelo con errores t; una varianza que crece con la temperatura se modela, y unos errores AR(1) en el orden de prueba duplican el ancho del intervalo de la pendiente.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html.

El material de Matemática está en proceso de curado: puede tener errores.

El [cap. 8](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html) resolvió la regresión con lápiz: previa normal-gamma, errores $\varepsilon\sim N(0,\sigma^2I)$ y una posterior que se escribe con cuatro fórmulas. Aquí se cambian las dos piezas. Primero la previa: independiente de $\sigma^2$, con picos en cero o con colas gruesas. Después la verosimilitud: errores con colas pesadas, con varianza que cambia o correlacionados. Un error con matriz de covarianza distinta de $\sigma^2I$ se llama **no esférico** (*non-spherical*): sus curvas de nivel ya no son esferas. Ninguno de esos cambios tiene posterior cerrada, pero todos se resuelven con el muestreo del [cap. 7](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html) o con una malla de una dimensión.

**Observación 9.1** (La fábrica). Las 30 baterías de Celdas Ejemplo del [cap. 8](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html) (autonomía contra temperatura $T$ y ciclos $c$, conjunto `regresion` de `celdas.py`) vuelven en cuatro variantes simuladas con semilla 2026 a partir de la misma recta verdadera $13{,}2-0{,}045\,T-0{,}18\,c$; todas son ficticias. **Con un atípico**: la semilla elige la batería 26 (22,8 °C, 5,4 cientos de ciclos) y le resta 2,5 h, que quedan en 8,73. **Heterocedástica**: los mismos regresores con error de desviación $0{,}45\,e^{0{,}08(T-27)}$, de 0,17 h a 15 °C a 1,27 a 40 °C. **AR(1)**: las baterías se probaron de la más fría a la más caliente y el error sigue, en ese orden, $\varepsilon_t=0{,}7\,\varepsilon_{t-1}+u_t$ con desviación marginal 0,45. **Con ruido**: las 30 originales más tres columnas que no influyen en la autonomía: la humedad del almacén (%), la tensión de carga (V) y el mes de fabricación.

## Previas no conjugadas y el muestreador de Gibbs por bloques

> **Imagínalo así.** Dos personas cuelgan un cuadro. Una solo puede mover el clavo a la izquierda o a la derecha; la otra, solo subirlo o bajarlo. Se turnan: la primera lo deja en el mejor lugar horizontal para la altura que tiene, la segunda en la mejor altura para esa posición horizontal, y así. Ninguna resuelve el problema completo, pero con unas pocas vueltas el cuadro queda donde debe. El muestreador de Gibbs hace lo mismo con los coeficientes y la varianza, con una diferencia: en cada turno no pone el mejor valor, sino un valor al azar de la distribución que corresponde.

En la previa conjugada, la incertidumbre de $\beta$ se escala con $\sigma^2$: si el ruido resulta grande, la previa del proveedor se debilita sola. Muchas veces no se quiere eso: la hoja técnica dice $-0{,}05\pm0{,}02$ h por grado, sin importar cuánto ruido tengan las mediciones de la fábrica.

**Definición 9.2** (previa semiconjugada). La **previa semiconjugada** (*semi-conjugate prior*) del modelo lineal toma $\beta$ y $\sigma^2$ independientes, con GI la gamma inversa del [cap. 8](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html):

$$
\beta\sim N_p(m_0,V_0),\qquad \sigma^2\sim\text{GI}(a_0,b_0).\tag{9.1}
$$

Con esa previa la posterior conjunta ya no es normal-gamma y la marginal de $\beta$ no es una $t$. Pero cada parámetro, con el otro fijo, sí tiene una distribución conocida.

**Proposición 9.3** (las condicionales completas del modelo lineal). Con la previa [(9.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#eq:bay09-semi) y $y\mid\beta,\sigma^2\sim N_n(X\beta,\sigma^2I)$,

$$
\beta\mid\sigma^2,y\sim N_p(m_1,V_1),\quad V_1=\Bigl(V_0^{-1}+\tfrac{X'X}{\sigma^2}\Bigr)^{-1},\quad m_1=V_1\Bigl(V_0^{-1}m_0+\tfrac{X'y}{\sigma^2}\Bigr),\tag{9.2}
$$

$$
\sigma^2\mid\beta,y\sim\text{GI}\Bigl(a_0+\tfrac n2,\ b_0+\tfrac12\|y-X\beta\|^2\Bigr).\tag{9.3}
$$

**Demostración · [Proposición 9.3](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#bay09-condic).** La posterior conjunta es proporcional a

$$
(\sigma^2)^{-n/2}e^{-\|y-X\beta\|^2/(2\sigma^2)}\,e^{-\frac12(\beta-m_0)'V_0^{-1}(\beta-m_0)}\,(\sigma^2)^{-a_0-1}e^{-b_0/\sigma^2}.
$$

Con $\sigma^2$ fijo, lo que depende de $\beta$ es

$$
\exp\{-\frac12[\beta'(V_0^{-1}+X'X/\sigma^2)\beta-2\beta'(V_0^{-1}m_0+X'y/\sigma^2)]\},
$$

y completar el cuadrado como en el [cap. 8](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html) da el núcleo de $N(m_1,V_1)$. Con $\beta$ fijo, lo que depende de $\sigma^2$ es

$$
(\sigma^2)^{-(a_0+n/2)-1}\exp\{-(b_0+\frac12\|y-X\beta\|^2)/\sigma^2\},
$$

el núcleo de la gamma inversa [(9.3)](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#eq:bay09-cs). $\blacksquare$

∎

El **muestreador de Gibbs por bloques** (*blocked Gibbs sampler*) alterna las dos: saca el bloque completo $\beta^{(s)}$ de [(9.2)](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#eq:bay09-cb) con $\sigma^{2(s-1)}$, luego $\sigma^{2(s)}$ de [(9.3)](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#eq:bay09-cs) con $\beta^{(s)}$, y repite. Sacar los $p$ coeficientes juntos, y no uno por uno, evita el zigzag lento que producen los coeficientes correlacionados. Por qué la cadena converge a la posterior es materia de [Simulación](https://aaramirez.github.io/mate-simulacion/temario.html); cómo se diagnostica, del [cap. 7](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html).

**Ejemplo 9.4** (el proveedor, independiente del ruido). Con $m_0=(13;\ -0{,}05;\ -0{,}20)$, $V_0=\operatorname{diag}(1;\ 0{,}02^2;\ 0{,}1^2)$, $a_0=3$, $b_0=0{,}5$ y 6000 iteraciones (semilla 2026, las primeras 1000 descartadas), las medias posteriores son $13{,}2538$, $-0{,}0517$ y $-0{,}1614$, con intervalos del 95 % $(12{,}7036;\ 13{,}8202)$, $(-0{,}0695;\ -0{,}0340)$ y $(-0{,}2415;\ -0{,}0818)$, y $E(\sigma^2\mid y)=0{,}2114$. La autocorrelación de orden 1 de las cadenas es de 0,008 o menos: $\beta$ y $\sigma^2$ dependen poco entre sí a posteriori, y cada vuelta da una muestra casi independiente. Los números quedan muy cerca de la previa conjugada del [cap. 8](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html), porque con 30 baterías $\sigma^2$ está bien determinada y casi no importa si la previa se escala con ella.

*Diagrama: **El Gibbs por bloques del modelo lineal.** Desde un $\sigma^2$ inicial, sacar los coeficientes de la normal [(9.2)](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#eq:bay09-cb), sacar la varianza de la gamma inversa [(9.3)](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#eq:bay09-cs), guardar el par y volver; al final, descartar el calentamiento y diagnosticar.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#09-diagrama-1))

*Diagrama: **La escalera.** El camino de las primeras diez iteraciones en el plano $(\beta_T,\sigma^2)$, desde un inicio lejano: tramos horizontales al actualizar $\beta$ y verticales al actualizar $\sigma^2$, hasta la nube de las muestras.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#09-diagrama-2))

El mismo muestreador funciona con la previa conjugada. Ahí la condicional de $\beta$ es $N(m_n,\sigma^2V_n)$ y la de $\sigma^2$ es

$$
\text{GI}\bigl(a_n+\frac p2,\ b_n+\frac12(\beta-m_n)'V_n^{-1}(\beta-m_n)\bigr),
$$

por el teorema de la posterior conjugada del capítulo anterior; la ventaja es que se conoce la respuesta exacta, la $t_{36}$ de $\beta_T$, y se puede comprobar que el muestreador la encuentra.

> **Laboratorio interactivo: Gibbs por bloques animado: alterna la actualización de los coeficientes y de la varianza y mira la cadena avanzar en escalera**
>
> Con la previa conjugada del proveedor y las 30 baterías, la cadena empieza lejos ($\beta_T=0$, $\sigma^2=1{,}2$). «Un paso» hace una sola actualización: la de $\beta$ (tramo horizontal en el plano $(\beta_T,\sigma^2)$) o la de $\sigma^2$ (tramo vertical). «Correr hasta 2000» y «Hasta 10 000» avanzan por tandas sin trabar la página. Abajo, el histograma de las muestras de $\beta_T$ junto a la $t_{36}(-0{,}0515;\ 0{,}0081)$ exacta, y la lectura compara la media y la desviación simuladas con las exactas. ¿Cuántos pasos tarda en llegar a la nube?
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#09-lab-3

## Ridge y lasso como estimadores MAP con previa normal y de Laplace

El estimador MAP (*maximum a posteriori*) es la moda de la posterior, el que minimiza la pérdida 0-1 en el [cap. 4](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html).

La regularización clásica, que [Modelos lineales](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html) y [Aprendizaje estadístico](https://aaramirez.github.io/aprendizaje-estadistico/02-regresion-y-regularizacion.html) presentan como penalizaciones, tiene una lectura bayesiana directa: cada penalización es menos el logaritmo de una previa. En esta sección y la siguiente las covariables están **estandarizadas** (media 0 y desviación 1), la respuesta centrada y el intercepto fuera, para que una sola escala de previa sirva a todos los coeficientes.

**Proposición 9.5** (ridge y lasso son modas posteriores). Con $\sigma^2$ fijo y $y\mid\beta\sim N(X\beta,\sigma^2I)$:

1. Si los $\beta_j$ son independientes $N(0,\sigma^2/\lambda)$, la moda posterior (el estimador MAP) es el estimador **ridge**

$$
\hat\beta_R=\arg\min_\beta\{\|y-X\beta\|^2+\lambda\|\beta\|_2^2\}=(X'X+\lambda I)^{-1}X'y.
$$

2. Si los $\beta_j$ son independientes con densidad de **Laplace** (*Laplace*, exponencial doble) $\pi(\beta_j)=\frac{\lambda}{4\sigma^2}e^{-\lambda|\beta_j|/(2\sigma^2)}$, la moda posterior es el estimador **lasso** $\hat\beta_L=\arg\min_\beta\{\|y-X\beta\|^2+\lambda\|\beta\|_1\}$.

**Demostración · [Proposición 9.5](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#bay09-map).** La moda maximiza $\log p(y\mid\beta)+\log\pi(\beta)$, es decir, minimiza $-2\sigma^2$ veces esa suma. Como $-2\sigma^2\log p(y\mid\beta)=\|y-X\beta\|^2+\text{cte}$, falta el término de la previa. En el caso normal,

$$
-2\sigma^2\log\pi(\beta)=-2\sigma^2\sum_j\bigl(-\frac{\lambda\beta_j^2}{2\sigma^2}\bigr)+\text{cte}=\lambda\|\beta\|_2^2+\text{cte};
$$

el objetivo es estrictamente convexo y su gradiente $-2X'(y-X\beta)+2\lambda\beta$ se anula en $(X'X+\lambda I)^{-1}X'y$. En el de Laplace,

$$
-2\sigma^2\log\pi(\beta)=-2\sigma^2\sum_j\bigl(-\frac{\lambda|\beta_j|}{2\sigma^2}\bigr)+\text{cte}=\lambda\|\beta\|_1+\text{cte}.
$$

Las constantes no cambian dónde está el mínimo. $\blacksquare$

∎

La diferencia entre los dos está en la forma de la previa en cero. La normal es redonda: su logaritmo tiene derivada cero en el origen, y empujar un coeficiente chico hasta cero no ahorra nada. La de Laplace tiene un pico: su logaritmo tiene pendiente $\pm\lambda/(2\sigma^2)$ en el origen, y si la verosimilitud empuja menos que eso, el coeficiente se queda exactamente en cero. Geométricamente, el lasso minimiza la suma de cuadrados en un rombo, y las elipses tocan el rombo con frecuencia en una esquina.

*Diagrama: **El círculo y el rombo.** Curvas de nivel de la suma de cuadrados alrededor de mínimos cuadrados en el plano de las dos pendientes estandarizadas, el círculo de la previa normal y el rombo de la de Laplace, del mismo radio, 0,15. El círculo se toca en $(-0{,}122;\ -0{,}087)$; el rombo, en la esquina $(-0{,}15;\ 0)$: lasso apaga los ciclos.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#09-diagrama-3))

**Ejemplo 9.6** (tres columnas de ruido). Con la variante con ruido y los cinco regresores estandarizados (temperatura, ciclos, humedad, tensión, mes), mínimos cuadrados da (−0,4596; −0,3135; 0,0267; −0,0160; 0,1579). Ridge con $\lambda=10$ encoge todos sin anular ninguno: (−0,3511; −0,2416; 0,0112; −0,0150; 0,0978). Lasso con $\lambda=10$ da $(-0{,}3108;\ -0{,}1451;\ 0;\ 0;\ 0)$. Al bajar $\lambda$ desde muy grande, los coeficientes del lasso salen de cero en este orden: temperatura en $\lambda=30{,}5$, ciclos en $20{,}5$, mes en $6{,}9$, humedad en $1{,}6$ y tensión en $1{,}1$. El mes, que no influye, entra antes que dos ruidos: por azar, en estas 30 baterías está algo asociado con la autonomía.

Una advertencia: la moda es un solo punto. La media posterior con previa de Laplace, el **lasso bayesiano** (*Bayesian lasso*) de Park y Casella (2008), **nunca** es exactamente cero, y su intervalo creíble da algo que el lasso no da: cuánta incertidumbre hay en cada coeficiente. Park y Casella lo calculan con un Gibbs por bloques, escribiendo la Laplace como una normal cuya varianza tiene distribución exponencial, una mezcla de escala como la de la $t$ de la sección 4.

## Previas de selección: *spike and slab* y herradura

Una previa de selección quiere decir, para cada regresor, «o no influye nada, o influye con un tamaño que no conozco». Hay dos maneras de escribirlo.

**Definición 9.7** (punta y losa). La previa de **punta y losa** (*spike and slab*; Mitchell y Beauchamp, 1988) introduce un indicador $\gamma_j\in\{0,1\}$ por regresor:

$$
\gamma_j\sim\text{Bernoulli}(w),\qquad \beta_j\mid\gamma_j\sim(1-\gamma_j)\,\delta_0+\gamma_j\,N(0,v_j),\tag{9.4}
$$

donde $\delta_0$ es la masa puntual en cero (la punta) y la normal ancha es la losa. La **probabilidad posterior de inclusión** (*posterior inclusion probability*, PIP) es $P(\gamma_j=1\mid y)$.

Cada vector $\gamma$ es un submodelo: con $k$ regresores hay $2^k$. Si la losa es la previa g del [cap. 8](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html), la verosimilitud marginal de cada submodelo tiene forma cerrada y, con pocos regresores, la posterior se calcula **exacta** enumerándolos todos. Con muchos, George y McCulloch (1993) propusieron un Gibbs sobre los $\gamma_j$, que hoy se usa en los modelos de series estructurales.

**Ejemplo 9.8** (los 32 modelos). Con los cinco regresores de la variante con ruido, losa g con $g=n=30$ y los 32 submodelos igual de probables, las probabilidades de inclusión son: temperatura 1,000, ciclos 0,961, humedad 0,160, tensión 0,158 y mes 0,481. Los modelos más probables son {temperatura, ciclos} con 0,349 y {temperatura, ciclos, mes} con 0,334. El **modelo de probabilidad mediana** (Barbieri y Berger, 2004), el que incluye los regresores con PIP mayor que 1/2, es {temperatura, ciclos}: el correcto. El mes queda en duda, que es lo honesto con estos datos.

La **herradura** (*horseshoe*; Carvalho, Polson y Scott, 2010) consigue algo parecido sin indicadores, con una previa continua: una escala global $\tau$ para todos y una escala local $\lambda_j$ por coeficiente,

$$
\beta_j\mid\lambda_j,\tau\sim N(0,\lambda_j^2\tau^2),\qquad\lambda_j\sim C^+(0,1),\tag{9.5}
$$

con $C^+(0,1)$ la media Cauchy, la parte positiva de una Cauchy. La escala global encoge todo hacia cero; las locales, con colas de Cauchy, dejan escapar a los coeficientes que de verdad son grandes. El nombre sale del coeficiente de contracción.

**Proposición 9.9** (la herradura del coeficiente de contracción). En el problema de una media normal, $y\mid\beta\sim N(\beta,1)$ con $\beta\mid\lambda\sim N(0,\lambda^2)$ ($\tau=1$), la media posterior dado $\lambda$ es $E(\beta\mid y,\lambda)=(1-\kappa)\,y$ con $\kappa=1/(1+\lambda^2)$, y si $\lambda\sim C^+(0,1)$, entonces $\kappa\sim\text{Beta}(\frac12,\frac12)$. Por lo tanto $E(\beta\mid y)=\bigl(1-E(\kappa\mid y)\bigr)\,y$.

**Demostración · [Proposición 9.9](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#bay09-kappa).** Dado $\lambda$, es la normal-normal del [cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html) con precisión de la previa $1/\lambda^2$ y de los datos 1: la media posterior es $\frac{y}{1+1/\lambda^2}=\frac{\lambda^2}{1+\lambda^2}y=(1-\kappa)y$. Para la ley de $\kappa$: $\lambda=\sqrt{(1-\kappa)/\kappa}$ es decreciente en $\kappa\in(0,1)$, con

$$
|d\lambda/d\kappa|=\frac{1}{2\kappa^2}\sqrt{\kappa/(1-\kappa)}=\frac12\kappa^{-3/2}(1-\kappa)^{-1/2}.
$$

La densidad de $\lambda$ es $\frac2\pi(1+\lambda^2)^{-1}=\frac2\pi\kappa$, así que la de $\kappa$ es

$$
\frac2\pi\kappa\cdot\frac12\kappa^{-3/2}(1-\kappa)^{-1/2}=\frac1\pi\kappa^{-1/2}(1-\kappa)^{-1/2},
$$

la $\text{Beta}(\frac12,\frac12)$. La última igualdad es la ley de la esperanza total. $\blacksquare$

∎

La $\text{Beta}(\frac12,\frac12)$ tiene forma de U, de herradura: la previa pone mucha probabilidad en $\kappa\approx1$ (encoger todo) y en $\kappa\approx0$ (no encoger nada), y poca en el medio. La normal, en cambio, encoge todos los coeficientes por la misma fracción, $\tau^2/(1+\tau^2)$.

*Diagrama: **Tres previas y lo que hacen.** A la izquierda, las densidades normal, de Laplace y de herradura con la misma escala. A la derecha, la media posterior contra el valor observado: la normal es una recta de pendiente 1/2, la de Laplace corre los grandes una constante y la herradura deja los grandes casi intactos y aplasta los chicos.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#09-diagrama-4))

> **Laboratorio interactivo: Compara las previas normal, Laplace y herradura sobre los mismos coeficientes y mira cuáles se van a cero**
>
> Diez coeficientes verdaderos, seis en cero y cuatro de 1,5 a 6, se observan con ruido $N(0,1)$ (semilla 2026; «Otra semilla» cambia el ruido). La gráfica dibuja la media posterior $E(\beta\mid y)$ con cada previa y pone los diez valores observados sobre las curvas; la tabla da los números y marca en verde los que quedan a menos de 0,5 de cero; la casilla agrega la moda de Laplace, el lasso, que es exactamente cero en una franja. Mueve la escala global $\tau$: ¿con qué previa el error total es menor cuando $\tau$ es chico? ¿Y qué le pasa al coeficiente de 6 con la normal?
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#09-lab-1

En PyMC, la herradura con $\tau\sim C^+(0,\tau_0)$, $\tau_0=\frac{p_0}{p-p_0}\frac{\sigma}{\sqrt n}$ y $p_0=2$ regresores esperados (la recomendación de Piironen y Vehtari, 2017) da para la variante con ruido las medias posteriores $-0{,}4302$ (temperatura), $-0{,}2393$ (ciclos), $0{,}0082$ (humedad), $-0{,}0090$ (tensión) y $0{,}0707$ (mes): los tres ruidos encogidos casi a cero, el mes menos, y la temperatura apenas tocada. La herradura es difícil de muestrear: con `target_accept=0.99` quedaron 9 transiciones divergentes de 4000, el mismo problema de geometría que el embudo de Neal del [cap. 11](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html).

*Diagrama: **Selección con punta y losa, y el camino del lasso.** Las probabilidades de inclusión de los cinco regresores con la enumeración exacta, y los cinco coeficientes del lasso contra $\lambda$, que salen de cero en orden.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#09-diagrama-5))

## Errores con colas pesadas: la t de Student como mezcla de normales

Un solo dato malo, una batería mal medida o mal registrada, puede mover mucho la recta de mínimos cuadrados, porque el error normal castiga los residuos grandes al cuadrado. La salida bayesiana no es borrar el dato, sino cambiar la verosimilitud por una con colas más gruesas: la $t$ de Student.

**Teorema 9.10** (la t de Student es una mezcla de normales). Si $\varepsilon\mid\lambda\sim N(0,\sigma^2/\lambda)$ y $\lambda\sim\text{Gamma}(\frac\nu2,\frac\nu2)$ (forma y tasa), entonces $\varepsilon\sim t_\nu(0,\sigma)$.

**Demostración · [Teorema 9.10](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#bay09-mezcla).** La densidad marginal es

$$
p(\varepsilon)=\int_0^\infty\sqrt{\tfrac{\lambda}{2\pi\sigma^2}}e^{-\lambda\varepsilon^2/(2\sigma^2)}\,\frac{(\nu/2)^{\nu/2}}{\Gamma(\nu/2)}\lambda^{\nu/2-1}e^{-\nu\lambda/2}\,d\lambda=\frac{(\nu/2)^{\nu/2}}{\Gamma(\nu/2)\sqrt{2\pi\sigma^2}}\int_0^\infty\lambda^{\frac{\nu+1}2-1}e^{-\lambda\frac{\nu+\varepsilon^2/\sigma^2}{2}}\,d\lambda.
$$

La integral es la de un núcleo gamma: vale $\Gamma(\frac{\nu+1}2)\bigl(\frac{\nu+\varepsilon^2/\sigma^2}2\bigr)^{-\frac{\nu+1}2}$. Reuniendo constantes,

$$
p(\varepsilon)=\frac{\Gamma(\frac{\nu+1}2)}{\Gamma(\frac\nu2)\sqrt{\nu\pi}\,\sigma}\bigl(1+\frac{\varepsilon^2}{\nu\sigma^2}\bigr)^{-\frac{\nu+1}2},
$$

la densidad de $t_\nu(0,\sigma)$. $\blacksquare$

∎

Cada dato tiene así su propia precisión $\lambda_i$. Esa variable latente es lo que vuelve fácil el muestreo: dados los $\lambda_i$, el modelo es una regresión normal con pesos, y dados los coeficientes, cada $\lambda_i$ tiene condicional gamma.

**Corolario 9.11** (el Gibbs de la regresión con errores t). En $y_i=x_i'\beta+\varepsilon_i$ con $\varepsilon_i\mid\lambda_i\sim N(0,\sigma^2/\lambda_i)$, $\lambda_i\sim\text{Gamma}(\frac\nu2,\frac\nu2)$ independientes, $\nu$ fijo y previa $\pi(\beta,\sigma^2)\propto1/\sigma^2$: $\beta\mid\lambda,\sigma^2,y\sim N\bigl(b_\lambda,\sigma^2(X'\Lambda X)^{-1}\bigr)$ con $\Lambda=\operatorname{diag}(\lambda_i)$ y $b_\lambda$ el estimador de mínimos cuadrados ponderados; $\sigma^2\mid\beta,\lambda,y\sim\text{GI}\bigl(\frac n2,\frac12\sum\lambda_ir_i^2\bigr)$ con $r_i=y_i-x_i'\beta$; y

$$
\lambda_i\mid\beta,\sigma^2,y\sim\text{Gamma}\Bigl(\frac{\nu+1}2,\ \frac{\nu+r_i^2/\sigma^2}2\Bigr),\qquad E(\lambda_i\mid\beta,\sigma^2,y)=\frac{\nu+1}{\nu+r_i^2/\sigma^2}.\tag{9.6}
$$

**Demostración · [Corolario 9.11](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#bay09-pesos).** Lo que depende de $\lambda_i$ en la posterior conjunta es

$$
\lambda_i^{1/2}e^{-\lambda_ir_i^2/(2\sigma^2)}\cdot\lambda_i^{\nu/2-1}e^{-\nu\lambda_i/2}=\lambda_i^{\frac{\nu+1}2-1}e^{-\lambda_i(\nu+r_i^2/\sigma^2)/2},
$$

el núcleo de la gamma de [(9.6)](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#eq:bay09-lam); su media es forma sobre tasa. Lo que depende de $\beta$ es $\exp\{-\frac1{2\sigma^2}\sum\lambda_i(y_i-x_i'\beta)^2\}$, la normal centrada en mínimos cuadrados ponderados, como en la proposición de la previa de referencia del [cap. 8](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html) con los datos multiplicados por $\sqrt{\lambda_i}$. Lo que depende de $\sigma^2$ es $(\sigma^2)^{-n/2-1}\exp\{-\sum\lambda_ir_i^2/(2\sigma^2)\}$. $\blacksquare$

∎

El peso [(9.6)](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#eq:bay09-lam) es la clave: un residuo de varias desviaciones recibe un peso chico y deja de arrastrar la recta.

*Diagrama: **La $t$ como mezcla.** Quince normales con varianzas sacadas de la gamma inversa, angostas y anchas, y su promedio, la $t_4$, con colas mucho más gruesas que la normal estándar.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#09-diagrama-6))

**Ejemplo 9.12** (la batería 26). En la variante con un atípico, mínimos cuadrados da $(13{,}1523;\ -0{,}0463;\ -0{,}1925)$ con $s=0{,}6508$: la pendiente de los ciclos se infla de $-0{,}1549$ a $-0{,}1925$ y su intervalo se abre a $(-0{,}3290;\ -0{,}0559)$. Con errores $t_4$, previa $1/\sigma^2$ y 6000 iteraciones del Gibbs (semilla 2026, 1000 descartadas): $\beta_T=-0{,}0545$ con intervalo $(-0{,}0777;\ -0{,}0302)$ y $\beta_c=-0{,}1624$ con $(-0{,}2720;\ -0{,}0549)$, cerca de los valores sin el atípico. La media posterior del peso de la batería 26 es $E(\lambda_{26}\mid y)=0{,}154$; la mediana de los pesos de las otras 29, $1{,}086$.

*Diagrama: **El atípico y sus pesos.** La batería 26 y las demás, con tamaño según su peso en la $t_4$; la recta normal se inclina hacia el atípico, la $t$ casi coincide con la de los datos limpios.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#09-diagrama-7))

> **Laboratorio interactivo: Agrega un dato atípico y compara la recta con errores normales y con errores t**
>
> Las 30 baterías con autonomía ajustada a 4 cientos de ciclos y el atípico de la semilla 2026 en naranja. Un clic o un toque mueve el atípico a otro lugar (una batería con 4 cientos de ciclos); «Sin atípico» lo quita. La recta azul es mínimos cuadrados; la verde, la moda posterior con errores $t_\nu$ y previa plana, calculada iterando los pesos [(9.6)](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#eq:bay09-lam). El tamaño de cada punto es su peso. Lleva el atípico al extremo de la temperatura, donde tiene más palanca, y mueve $\nu$: con $\nu=30$ la $t$ casi es normal; con $\nu=1$, la Cauchy, el atípico casi no pesa.
>
> Haz clic (o toca) en la gráfica para mover el atípico, una batería con 4 cientos de ciclos, a esa temperatura y esa autonomía.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#09-lab-2

¿Y si no se sabe cuánto pesan las colas? Se le pone previa a $\nu$, por ejemplo $\text{Gamma}(2;\ 0{,}1)$ (Juárez y Steel, 2010), de media 20, y los datos deciden. Esa es la práctica.

**Observación 9.13** (PyMC en Windows). En Windows sin compilador de C, PyTensor avisa que no encuentra `g++` y usa Python puro: el muestreo es más lento. Cada uno de los dos ajustes de la práctica tarda unos 6 a 10 segundos con 4 cadenas de 1000 muestras.

### Práctica (en la terminal): Errores t en PyMC: ¿detecta la posterior de ν las colas pesadas?

Vas a ajustar la regresión con errores $t$ y $\nu$ desconocido a las 30 baterías y a la versión con la batería 26 rebajada 2,5 h. Trabaja en la carpeta `estadistica-bayesiana` del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html), con el entorno activado:

```
# Windows
cd $HOME\estadistica-bayesiana
.venv\Scripts\activate

# macOS y Linux
cd ~/estadistica-bayesiana
source .venv/bin/activate
```

1. Guarda este programa como `errores_t.py` en esa carpeta.

```
"""Regresión con errores t de Student en PyMC, con y sin un dato atípico.

Uso: python errores_t.py   (en la carpeta estadistica-bayesiana, junto a celdas.py)
"""
import time

import arviz as az
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pymc as pm
from celdas import cargar

pd.set_option("display.width", 200)
pd.set_option("display.max_columns", 20)

limpio = cargar("regresion")
sucio = limpio.copy()
rng = np.random.default_rng(2026)
i = int(rng.integers(30))                        # la semilla elige la batería
sucio.loc[i, "horas"] = round(sucio.loc[i, "horas"] - 2.5, 2)
print("atípico: batería", i + 1, sucio.loc[i].to_dict())

def ajustar(d):
    with pm.Model():
        b0 = pm.Normal("b0", 12, 5)
        bT = pm.Normal("bT", 0, 1)
        bc = pm.Normal("bc", 0, 1)
        sigma = pm.HalfNormal("sigma", 1)
        nu = pm.Gamma("nu", alpha=2, beta=0.1)   # previa de los grados de libertad, media 20
        mu = b0 + bT * d.temperatura.to_numpy() + bc * d.ciclos.to_numpy()
        pm.StudentT("horas", nu=nu, mu=mu, sigma=sigma, observed=d.horas.to_numpy())
        return pm.sample(draws=1000, tune=1000, chains=4, cores=1, random_seed=2026, progressbar=False)

res = {}
for nombre, d in [("limpio", limpio), ("con atípico", sucio)]:
    t0 = time.time()
    res[nombre] = ajustar(d)
    print(f"\n{nombre} ({time.time() - t0:.0f} s)")
    print(az.summary(res[nombre], ci_prob=0.95, round_to=4))
    nu = res[nombre].posterior["nu"].to_numpy().ravel()
    print("mediana de nu:", round(np.median(nu), 1), " P(nu < 10):", round((nu < 10).mean(), 3))

x = np.linspace(0, 60, 300)
for nombre, color in [("limpio", "tab:blue"), ("con atípico", "tab:red")]:
    nu = res[nombre].posterior["nu"].to_numpy().ravel()
    plt.hist(nu, bins=60, range=(0, 60), density=True, alpha=0.5, color=color, label=nombre)
plt.plot(x, x * np.exp(-0.1 * x) * 0.01, "k--", label="previa Gamma(2; 0,1)")
plt.xlabel("grados de libertad ν")
plt.legend()
plt.savefig("errores_t.png", dpi=120)
plt.show()
```

2. Ejecútalo:

```
python errores_t.py
```

**Qué observar:** el programa elige la batería 26 y la deja en 8,73 h. Con los datos limpios, la posterior de $\nu$ es ancha y se parece a la previa: mediana 18,7, media 22,0 y $P(\nu<10\mid y)=0{,}183$; con 30 baterías normales no hay evidencia de colas gruesas. Con el atípico, la posterior se corre a la izquierda: mediana 8,8 y $P(\nu<10\mid y)=0{,}563$; un solo dato a más de cinco desviaciones basta para que el modelo prefiera colas gruesas. Las pendientes casi no cambian entre los dos ajustes ($\beta_T$: $-0{,}0543$ y $-0{,}0524$; $\beta_c$: $-0{,}1542$ y $-0{,}1698$), mientras que con errores normales $\beta_c$ habría pasado a $-0{,}1925$. El histograma muestra las dos posteriores de $\nu$ y la previa.

## Heterocedasticidad: modelar la varianza

En la variante heterocedástica, las baterías que trabajan en calor varían más. [Modelos lineales](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html) lo trata con mínimos cuadrados ponderados y con los errores estándar robustos de White; aquí la varianza se vuelve parte del modelo y su parámetro tiene posterior:

$$
y_i\sim N(x_i'\beta,\ \sigma_i^2),\qquad \log\sigma_i=\gamma_0+\gamma_1(T_i-27).\tag{9.7}
$$

El logaritmo garantiza $\sigma_i>0$ con cualquier $\gamma$; centrar la temperatura en 27 °C hace que $\sigma_0=e^{\gamma_0}$ sea la desviación de una batería típica.

**Proposición 9.14** (la posterior de γ₁ en una dimensión). Con previas planas en $\beta$, $\log\sigma_0$ y $\gamma_1$ y pesos $w_i=e^{-2\gamma_1(T_i-27)}$, $W=\operatorname{diag}(w_i)$ y la suma de cuadrados de los errores ponderada, SCE, dado $\gamma_1$ la posterior de $\beta$ es $t_{n-p}\bigl(b_W,\ s_W^2(X'WX)^{-1}\bigr)$ con $b_W$ el estimador de mínimos cuadrados ponderados y $s_W^2=\text{SCE}_W/(n-p)$, y la marginal de $\gamma_1$ es

$$
\pi(\gamma_1\mid y)\propto|W|^{1/2}\,|X'WX|^{-1/2}\,\text{SCE}_W^{-(n-p)/2},\qquad \text{SCE}_W=\sum_iw_i(y_i-x_i'b_W)^2.\tag{9.8}
$$

**Demostración · [Proposición 9.14](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#bay09-hetpost).** Con $\sigma_i^2=\sigma_0^2/w_i$, la verosimilitud es

$$
\prod_i\sqrt{w_i}\,(2\pi\sigma_0^2)^{-1/2}\exp\{-w_i(y_i-x_i'\beta)^2/(2\sigma_0^2)\}=|W|^{1/2}(2\pi\sigma_0^2)^{-n/2}\exp\{-\|W^{1/2}(y-X\beta)\|^2/(2\sigma_0^2)\}.
$$

Dado $\gamma_1$, es la regresión normal con datos $W^{1/2}y$ y diseño $W^{1/2}X$, con el factor extra $|W|^{1/2}$, que no depende de $\beta$ ni de $\sigma_0$. La previa plana en $\log\sigma_0$ es $\pi(\sigma_0^2)\propto1/\sigma_0^2$, y la proposición de la previa de referencia del [cap. 8](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html) da la $t$. Al integrar $\beta$ queda $|X'WX|^{-1/2}$ por la integral gaussiana y $(\sigma_0^2)^{p/2}$; al integrar $\sigma_0^2$,

$$
\int(\sigma_0^2)^{-(n-p)/2-1}e^{-\text{SCE}_W/(2\sigma_0^2)}d\sigma_0^2\propto\text{SCE}_W^{-(n-p)/2}.
$$

Junto con $|W|^{1/2}$, es [(9.8)](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#eq:bay09-hetg). $\blacksquare$

∎

Con una sola dimensión, la marginal [(9.8)](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#eq:bay09-hetg) se evalúa en una malla fina y no hace falta muestrear.

**Ejemplo 9.15** (más calor, más dispersión). Con la variante heterocedástica, mínimos cuadrados da $(13{,}0881;\ -0{,}0370;\ -0{,}1996)$ con $s=0{,}4489$. La posterior de $\gamma_1$, en una malla de 3001 puntos, tiene media $0{,}0551$ e intervalo del 95 % $(0{,}0201;\ 0{,}0940)$, con $P(\gamma_1>0\mid y)=0{,}9993$ (la verdad es 0,08). En la moda, $\gamma_1=0{,}0530$, los coeficientes ponderados son $(13{,}1042;\ -0{,}0407;\ -0{,}1802)$ y $\sigma_0=0{,}3678$: la desviación estimada va de 0,195 h a 15 °C a 0,733 h a 40 °C. La banda predictiva con varianza constante tiene unas $\pm0{,}88$ h en todas partes; la modelada, $\pm0{,}38$ h a 15 °C y $\pm1{,}44$ h a 40 °C. Son semianchos sin la incertidumbre de los coeficientes; el laboratorio 4 la suma y da un poco más.

*Diagrama: **El embudo.** Las baterías de la variante heterocedástica, que se abren hacia el calor, con la banda constante, que sobra en frío y falta en calor, y la banda modelada, que sigue al embudo.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#09-diagrama-8))

> **Laboratorio interactivo: Heterocedasticidad: haz crecer la varianza con x y compara la banda predictiva con varianza constante y con varianza modelada**
>
> «Datos del capítulo» carga la variante heterocedástica; el deslizador $\gamma$ simula otras (con semilla) en que la desviación es $0{,}45\,e^{\gamma(T-27)}$. La gráfica dibuja las dos bandas del 95 %; abajo, la posterior de $\gamma_1$ de [(9.8)](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#eq:bay09-hetg) con la verdad en discontinua. La lectura da cuántas baterías caen fuera de cada banda y su ancho a 15 y a 40 °C. Con $\gamma=0$, ¿la posterior de $\gamma_1$ incluye el cero? ¿Desde qué $\gamma$ deja de incluirlo?
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#09-lab-4

## Errores autocorrelacionados AR(1) en la regresión bayesiana

Las 30 baterías de la variante AR(1) se probaron una tras otra en una cámara que se calentaba. Si algo del banco de pruebas (la calibración del medidor, la humedad del día) cambia despacio, los errores de baterías consecutivas se parecen: una racha de residuos positivos, luego una de negativos.

**Definición 9.16** (regresión con errores AR(1)). En el orden de medición $t=1,\dots,n$, $y_t=x_t'\beta+\varepsilon_t$ con

$$
\varepsilon_t=\rho\,\varepsilon_{t-1}+u_t,\qquad u_t\sim N(0,\sigma_u^2)\ \text{independientes},\qquad |\rho|<1,\tag{9.9}
$$

y $\varepsilon_1\sim N\bigl(0,\sigma_u^2/(1-\rho^2)\bigr)$, la distribución estacionaria. Es el **proceso autorregresivo de orden 1** (*first-order autoregressive process*, AR(1)) de [Series de tiempo](https://aaramirez.github.io/mate-series-de-tiempo/temario.html).

**Proposición 9.17** (la verosimilitud AR(1) es una regresión transformada). Sean $y^*_1=\sqrt{1-\rho^2}\,y_1$, $y^*_t=y_t-\rho y_{t-1}$ para $t\ge2$, y $X^*$ con las mismas operaciones sobre las filas de $X$ (la **transformación de Prais y Winsten**). Entonces

$$
p(y\mid\beta,\sigma_u^2,\rho)=\sqrt{1-\rho^2}\,(2\pi\sigma_u^2)^{-n/2}\exp\Bigl\{-\frac{\|y^*-X^*\beta\|^2}{2\sigma_u^2}\Bigr\}.\tag{9.10}
$$

**Demostración · [Proposición 9.17](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#bay09-pw).** Por la regla de la cadena, $p(\varepsilon_1,\dots,\varepsilon_n)=p(\varepsilon_1)\prod_{t\ge2}p(\varepsilon_t\mid\varepsilon_{t-1})$, porque $\varepsilon_t$ depende del pasado solo por $\varepsilon_{t-1}$. El primer factor es

$$
\sqrt{\tfrac{1-\rho^2}{2\pi\sigma_u^2}}\exp\{-\frac{(1-\rho^2)\varepsilon_1^2}{2\sigma_u^2}\}
$$

y cada uno de los otros,

$$
(2\pi\sigma_u^2)^{-1/2}\exp\{-\frac{(\varepsilon_t-\rho\varepsilon_{t-1})^2}{2\sigma_u^2}\}.
$$

Con $\varepsilon_t=y_t-x_t'\beta$, se tiene $\sqrt{1-\rho^2}\,\varepsilon_1=y^*_1-x^{*\prime}_1\beta$ y $\varepsilon_t-\rho\varepsilon_{t-1}=y^*_t-x^{*\prime}_t\beta$; la suma de los cuadrados es $\|y^*-X^*\beta\|^2$. El cambio de variable de $\varepsilon$ a $y$ es una traslación, con jacobiano 1. $\blacksquare$

∎

Con previas $\pi(\beta,\sigma_u^2)\propto1/\sigma_u^2$ y $\rho$ uniforme en $(-1,1)$, el Gibbs tiene tres bloques. Dado $\rho$, [(9.10)](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#eq:bay09-pw) es una regresión normal con datos transformados: $\beta$ es normal y $\sigma_u^2$ gamma inversa, como en la sección 1. Dados $\beta$ y $\sigma_u^2$, con $e_t=y_t-x_t'\beta$,

$$
\pi(\rho\mid\beta,\sigma_u^2,y)\propto\sqrt{1-\rho^2}\,\exp\Bigl\{-\frac{(1-\rho^2)e_1^2+\sum_{t\ge2}(e_t-\rho e_{t-1})^2}{2\sigma_u^2}\Bigr\},\qquad|\rho|<1,\tag{9.11}
$$

casi una normal truncada de media $\sum e_te_{t-1}/\sum_{t\ge2}e_{t-1}^2$; como es de una dimensión, se muestrea en una malla. También se puede integrar $\beta$ y $\sigma_u^2$ como en la [Proposición 9.14](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#bay09-hetpost) y dejar $\rho$ en una malla.

**Ejemplo 9.18** (la cámara que se calienta). Con la variante AR(1), mínimos cuadrados da $(12{,}7070;\ -0{,}0338;\ -0{,}1394)$, $s=0{,}2555$, y los residuos, en el orden de prueba, tienen autocorrelación de orden 1 de $0{,}451$ y estadístico de Durbin-Watson $1{,}073$. Ignorando la correlación, el intervalo del 95 % de $\beta_T$ es $(-0{,}0454;\ -0{,}0222)$: la verdad, $-0{,}045$, queda en el borde. El Gibbs de tres bloques, con 6000 iteraciones (semilla 2026, 1000 descartadas), da $E(\rho\mid y)=0{,}5565$ con intervalo $(0{,}1969;\ 0{,}9352)$, $\beta_T=-0{,}0315$ con $(-0{,}0540;\ -0{,}0039)$ y $\beta_c=-0{,}1329$ con $(-0{,}1730;\ -0{,}0944)$. Integrando en una malla de $\rho$, el intervalo de $\beta_T$ es $(-0{,}053;\ -0{,}005)$ y $E(\rho\mid y)=0{,}553$: lo mismo, salvo el error de Monte Carlo. El intervalo de $\beta_T$ es el doble de ancho que el que ignora la correlación, y el de $\beta_c$ casi no cambia.

¿Por qué solo cambia el de la temperatura? Porque las baterías se probaron en orden de temperatura: el regresor también avanza despacio en el tiempo, y una racha de errores positivos se confunde con un cambio de pendiente. Los ciclos, en cambio, saltan de una batería a otra sin orden, y la correlación del error se promedia. La regla general: ignorar la autocorrelación subestima la incertidumbre de los coeficientes de los regresores que también están autocorrelacionados.

*Diagrama: **Rachas y su costo.** Los residuos de mínimos cuadrados en el orden de prueba, en rachas, y las dos posteriores de $\beta_T$: la angosta que ignora $\rho$ y la ancha que lo modela.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#09-diagrama-9))

> **Laboratorio interactivo: Errores AR(1): mueve ρ y compara la posterior de la pendiente cuando se modela la autocorrelación y cuando se ignora**
>
> «Datos del capítulo» carga la variante AR(1); el deslizador $\rho$, de $-0{,}5$ a $0{,}95$, simula otras (con semilla) con la misma desviación marginal. Arriba, los residuos de mínimos cuadrados en el orden de prueba; abajo, la posterior de $\beta_T$ ignorando $\rho$, una $t_{27}$, y modelándolo, la mezcla sobre una malla de $\rho$ de las $t$ de la regresión transformada. La lectura da los dos intervalos, su ancho y si contienen la verdad. Con $\rho$ negativo, ¿cuál de los dos es más ancho? Cambia la semilla con $\rho=0{,}9$ y cuenta cuántas veces el intervalo que ignora $\rho$ deja afuera el $-0{,}045$.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#09-lab-5

*Diagrama: **Qué cambiar en el error.** Ajustar con errores normales y preguntar a los residuos: ¿colas gruesas? errores $t$; ¿dispersión que crece? modelar $\log\sigma$; ¿rachas en el orden de medición? AR(1). Después, reajustar y comparar con LOO (validación cruzada dejando uno fuera, del [cap. 6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html)), factores de Bayes y comprobaciones predictivas.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#09-diagrama-10))

> **En la práctica.** **Previas y errores a la medida.** En R, `brms` escribe todo esto en una línea: `family = student()` para errores $t$, `bf(horas ~ temperatura + ciclos, sigma ~ temperatura)` para modelar la varianza (la **regresión distribucional**) y `autocor = ar()` para errores AR; la herradura es `prior(horseshoe(), class = "b")`, y `projpred` selecciona variables proyectando la posterior del modelo completo. En Python, PyMC tiene `pm.StudentT`, `pm.Laplace` y `pm.HalfCauchy`, y Bambi acepta las mismas fórmulas que `brms`. `glmnet` (R) y `scikit-learn` calculan el camino completo del lasso en milisegundos. La punta y losa vive en los modelos de series estructurales bayesianas: el paquete `bsts` y la herramienta `CausalImpact` de Google, que mide el efecto de una campaña o de un cambio de precio, la usan para elegir qué series de control entran a la regresión. En `statsmodels`, `GLSAR` ajusta la regresión con errores AR por mínimos cuadrados generalizados, el equivalente clásico de esta sección.

## Ejercicios

**Ejercicio 9.1** ★☆☆. En una regresión con errores $t_4$, $\sigma=0{,}5$, una batería tiene residuo $r=1{,}5$ y otra $r=0{,}2$. Calcula el peso $E(\lambda_i\mid\beta,\sigma^2,y)$ de cada una.

**Pista.** Usa [(9.6)](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#eq:bay09-lam): $(\nu+1)/(\nu+r^2/\sigma^2)$.

**Solución.** Para $r=1{,}5$: $r^2/\sigma^2=9$ y el peso es $5/13=0{,}385$. Para $r=0{,}2$: $r^2/\sigma^2=0{,}16$ y el peso es $5/4{,}16=1{,}202$. La batería a tres desviaciones pesa un tercio de la típica.

**Ejercicio 9.2** ★☆☆. En el problema de medias normales $y_j\sim N(\beta_j,1)$ con previa de Laplace, el lasso es $\hat\beta_j=\operatorname{sign}(y_j)\max(|y_j|-c,0)$. Con $c=1{,}41$, calcula $\hat\beta_j$ para $y_j=0{,}8$, $-2{,}0$ y $3{,}0$.

**Pista.** Es un umbral suave: resta $c$ al valor absoluto, si queda positivo.

**Solución.** $0$, $-0{,}59$ y $1{,}59$. Los valores chicos van exactamente a cero y los grandes se corren $1{,}41$ hacia cero.

**Ejercicio 9.3** ★☆☆. Con las probabilidades de inclusión del ejemplo de los 32 modelos (temperatura 1,000, ciclos 0,961, humedad 0,160, tensión 0,158, mes 0,481), ¿qué variables tiene el modelo de probabilidad mediana? ¿Y si el mes hubiera tenido 0,52?

**Pista.** Incluye las de PIP mayor que 1/2.

**Solución.** {temperatura, ciclos}. Con 0,52, {temperatura, ciclos, mes}: el criterio es un umbral, y un regresor cerca de 1/2 merece mirar los datos con más cuidado.

**Ejercicio 9.4** ★★☆. Con la previa normal $\beta\sim N(0,\tau^2)$ en el problema $y\sim N(\beta,1)$, demuestra que $E(\beta\mid y)=\frac{\tau^2}{1+\tau^2}y$ y compara con la herradura: ¿qué fracción encoge cada una a un valor observado de 6 si $\tau=1$?

**Pista.** Es la normal-normal del [cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html). Para la herradura usa la [Proposición 9.9](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#bay09-kappa) y la gráfica del diagrama 4.

**Solución.** Precisiones 1 y $1/\tau^2$: media $\frac{y}{1+1/\tau^2}=\frac{\tau^2}{1+\tau^2}y$. Con $\tau=1$, la normal da 3: encoge a la mitad, sea cual sea $y$. La herradura da cerca de 5,66: con $y$ grande, $E(\kappa\mid y)$ es chico porque los $\lambda$ grandes explican mejor el dato, y casi no encoge.

**Ejercicio 9.5** ★★☆. Para la variante AR(1), las dos primeras baterías del orden de prueba tienen $(T,c,y)=(10{,}4;\ 4{,}0;\ 11{,}66)$ y $(16{,}2;\ 3{,}5;\ 11{,}67)$. Con $\rho=0{,}7$, escribe las dos primeras filas de $y^*$ y de $X^*$ de la transformación de Prais y Winsten.

**Pista.** $\sqrt{1-0{,}49}=0{,}7141$.

**Solución.** Fila 1: $y^*_1=0{,}7141\cdot11{,}66=8{,}327$ y $x^*_1=(0{,}7141;\ 7{,}427;\ 2{,}857)$. Fila 2: $y^*_2=11{,}67-0{,}7\cdot11{,}66=3{,}508$ y $x^*_2=(1-0{,}7;\ 16{,}2-7{,}28;\ 3{,}5-2{,}8)$, es decir, $x^*_2=(0{,}3;\ 8{,}92;\ 0{,}7)$.

**Ejercicio 9.6** ★★☆. Demuestra que si se descarta el primer factor de [(9.10)](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#eq:bay09-pw) (la verosimilitud condicional) y la previa de $\rho$ es uniforme en $(-1,1)$, la condicional completa de $\rho$ es una normal truncada a $(-1,1)$ con media $\hat\rho=\sum_{t\ge2}e_te_{t-1}/\sum_{t\ge2}e_{t-1}^2$ y varianza $\sigma_u^2/\sum_{t\ge2}e_{t-1}^2$.

**Pista.** Desarrolla $\sum(e_t-\rho e_{t-1})^2$ como un polinomio de grado 2 en $\rho$ y completa el cuadrado.

**Solución.** $\sum(e_t-\rho e_{t-1})^2=\rho^2S_{11}-2\rho S_{01}+S_{00}$ con $S_{11}=\sum e_{t-1}^2$ y $S_{01}=\sum e_te_{t-1}$. Completando el cuadrado, $S_{11}(\rho-S_{01}/S_{11})^2+\text{cte}$, y la condicional es proporcional a $\exp\{-S_{11}(\rho-\hat\rho)^2/(2\sigma_u^2)\}$ en $(-1,1)$: normal truncada de media $\hat\rho$ y varianza $\sigma_u^2/S_{11}$.

**Ejercicio 9.7** ★★★. Demuestra que la densidad de Laplace es una mezcla de escala de normales: si $\beta\mid s\sim N(0,s)$ y $s\sim\text{Exp}(\text{tasa }a^2/2)$, entonces $p(\beta)=\frac a2e^{-a|\beta|}$.

**Pista.** Usa

$$
\int_0^\infty s^{-1/2}e^{-u/s-vs}\,ds=\sqrt{\pi/v}\,e^{-2\sqrt{uv}}
$$

con $u=\beta^2/2$ y $v=a^2/2$.

**Solución**

$$
p(\beta)=\int_0^\infty(2\pi s)^{-1/2}e^{-\beta^2/(2s)}\frac{a^2}2e^{-a^2s/2}ds=\frac{a^2}{2\sqrt{2\pi}}\sqrt{\frac{\pi}{a^2/2}}\,e^{-2\sqrt{\beta^2a^2/4}}=\frac{a^2}{2\sqrt{2\pi}}\cdot\frac{\sqrt{2\pi}}{a}e^{-a|\beta|}=\frac a2e^{-a|\beta|}.
$$

**Ejercicio 9.8** ★★★. En la regresión con errores $t_\nu$ y $\nu\to\infty$, demuestra que la condicional [(9.6)](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#eq:bay09-lam) se concentra en $\lambda_i=1$ y que el Gibbs se reduce al de errores normales.

**Pista.** Calcula la media y la varianza de la gamma de [(9.6)](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#eq:bay09-lam) y haz tender $\nu$ a infinito.

**Solución.** La media es $\frac{\nu+1}{\nu+r_i^2/\sigma^2}\to1$ y la varianza, forma sobre tasa al cuadrado,

$$
\frac{(\nu+1)/2}{((\nu+r_i^2/\sigma^2)/2)^2}=\frac{2(\nu+1)}{(\nu+r_i^2/\sigma^2)^2}\to0.
$$

Por Chebyshev, $\lambda_i\to1$ en probabilidad, $\Lambda\to I$, y las condicionales de $\beta$ y $\sigma^2$ son las de la regresión normal con previa $1/\sigma^2$.

**Ejercicio 9.9** ★★☆. Con $\gamma_1=0{,}0530$ y $\sigma_0=0{,}3678$ (la moda de la variante heterocedástica), calcula la desviación del error a 10 °C y a 44 °C y el cociente entre ellas.

**Pista.** $\sigma(T)=\sigma_0e^{\gamma_1(T-27)}$.

**Solución.** A 10 °C, $0{,}3678\,e^{-0{,}901}=0{,}149$; a 44 °C, $0{,}3678\,e^{0{,}901}=0{,}906$. El cociente es $e^{0{,}053\cdot34}=e^{1{,}802}=6{,}06$: una batería en calor es seis veces más incierta que una en frío.

## Con la IA

### Prompt para la IA: ¿Qué previa para mis coeficientes?

```
Te voy a describir mi regresión: cuántos regresores tengo, cuántas observaciones, si espero que pocos o muchos influyan y si están correlacionados. Recomiéndame entre previa normal, Laplace, punta y losa y herradura, dime qué hiperparámetro tendría que fijar en cada una y cómo comprobaría con una predictiva previa que la escala es razonable.
```

### Prompt para la IA: Revisa mi Gibbs con errores t

```
Te paso mi código de un muestreador de Gibbs para una regresión con errores t de Student con variables latentes de precisión. Revisa que las condicionales completas de los coeficientes, la varianza y las precisiones latentes estén bien escritas (forma, tasa o escala) y señálame el primer error sin reescribir el código.
```

## La idea clave

Fuera de la previa conjugada y del error esférico no hay fórmulas cerradas, pero casi siempre hay condicionales completas sencillas, y un Gibbs por bloques las alterna. Las penalizaciones son previas: ridge es la moda con previa normal y lasso con previa de Laplace, cuyo pico en cero produce ceros exactos. La punta y losa calcula la probabilidad de que cada regresor importe, y la herradura encoge los chicos y respeta los grandes. Del lado del error, la $t$ es una mezcla de normales cuyas precisiones latentes bajan el peso de los atípicos; la varianza puede depender de un regresor, y los errores AR(1) se manejan transformando los datos. Cada supuesto que se cambia se nota en las cifras: un atípico pesa 0,15, la banda se abre con el calor y el intervalo de la pendiente se duplica. **Cada técnica de regularización es una previa, y cada supuesto sobre el error es una verosimilitud que se puede cambiar.**

## Pruébate

### Pruébate

- **¿Qué tiene de distinto la previa semiconjugada de la conjugada?**
  Respuesta: Que la previa de los coeficientes no se escala con $\sigma^2$: $\beta$ y $\sigma^2$ son independientes a priori.
- **¿Qué distribuciones alterna el Gibbs por bloques del modelo lineal?**
  Respuesta: Una normal para el bloque de coeficientes y una gamma inversa para la varianza.
- **¿Por qué el lasso da ceros exactos y ridge no?**
  Respuesta: Porque la previa de Laplace tiene un pico en cero, con pendiente distinta de cero en su logaritmo; la normal es redonda.
- **¿Qué es la probabilidad posterior de inclusión?**
  Respuesta: La probabilidad, dados los datos, de que el indicador de un regresor valga 1 en una previa de punta y losa.
- **¿Por qué la $t$ es más robusta que la normal?**
  Respuesta: Porque es una mezcla de normales con precisiones latentes, y un residuo grande recibe un peso chico.
- **¿Qué hace la transformación de Prais y Winsten?**
  Respuesta: Convierte la regresión con errores AR(1) en una regresión con errores independientes, restando a cada dato $\rho$ veces el anterior.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es la herradura regularizada de Piironen y Vehtari y qué problema de la herradura original corrige?
   Pista: busca «regularized horseshoe Piironen Vehtari slab».
2. ¿Qué es la previa R2-D2 (de *R² induced Dirichlet decomposition*) y por qué pone la previa sobre el coeficiente de determinación?
   Pista: busca «R2-D2 prior Zhang Bondell».
3. ¿Cómo se hace una regresión cuantílica bayesiana con la distribución de Laplace asimétrica?
   Pista: busca «Bayesian quantile regression asymmetric Laplace Yu Moyeed».
4. ¿Qué es la selección de variables por proyección predictiva y en qué se diferencia de mirar las probabilidades de inclusión?
   Pista: busca «projection predictive variable selection projpred».
5. ¿Qué es un modelo GARCH (heterocedasticidad condicional autorregresiva generalizada) y cómo se estima de forma bayesiana una varianza que cambia en el tiempo?
   Pista: busca «Bayesian GARCH estimation MCMC» (MCMC: Monte Carlo con cadenas de Markov).

## Para saber más

### Para saber más

- [Gibbs sampling](https://en.wikipedia.org/wiki/Gibbs_sampling) · el muestreador de Gibbs, en inglés
- [Spike-and-slab regression](https://en.wikipedia.org/wiki/Spike-and-slab_regression) · la previa de punta y losa, en inglés
- [Handling sparsity via the horseshoe](https://proceedings.mlr.press/v5/carvalho09a.html) · el artículo de Carvalho, Polson y Scott que presentó la herradura, en inglés
- [Sparsity information and regularization in the horseshoe and other shrinkage priors](https://arxiv.org/abs/1707.01694) · Piironen y Vehtari, la escala global y la herradura regularizada, en inglés
- [Estimating distributional models with brms](https://cran.r-project.org/web/packages/brms/vignettes/brms_distreg.html) · modelar la varianza con brms, en inglés
- [GLSAR (statsmodels)](https://www.statsmodels.org/stable/generated/statsmodels.regression.linear_model.GLSAR.html) · la regresión con errores AR por mínimos cuadrados generalizados, en inglés
- [CausalImpact](https://google.github.io/CausalImpact/CausalImpact.html) · series estructurales bayesianas con punta y losa, en inglés
