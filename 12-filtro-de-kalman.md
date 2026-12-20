---
titulo: "Modelos de espacio de estados y el filtro de Kalman"
curso: "Estadística bayesiana"
posicion: "Capítulo 12 de 13"
url: https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
---

# Modelos de espacio de estados y el filtro de Kalman

*La resistencia interna de una celda sube con el uso, pero cada medida del banco trae un error de casi 1 mΩ. El filtro de Kalman sigue el valor oculto aplicando la regla de Bayes cada día: la predicción del modelo es la previa, la medida la corrige, y la ganancia dice cuánto pesa cada una. Con q = 0,09 y r = 1, la ganancia se estabiliza en 0,2584 y el nivel filtrado del día 60 queda en 24,3229 mΩ. Este capítulo deduce el filtro, calcula la verosimilitud con los errores de predicción (−97,281), suaviza la serie hacia atrás con Rauch-Tung-Striebel y muestra cómo la misma maquinaria estima los modelos macroeconómicos de los bancos centrales.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html.

El material de Matemática está en proceso de curado: puede tener errores.

Hasta aquí el parámetro era fijo: la tasa de falla $p$ de la fábrica no cambiaba de un lote a otro, y cada dato nuevo solo afinaba la posterior. Este capítulo deja que lo desconocido **se mueva en el tiempo**. La posterior de ayer ya no sirve tal cual como previa de hoy, como en la actualización secuencial del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html): primero hay que empujarla con lo que se sabe de cómo cambia el estado, y recién después corregirla con el dato. Con normales, las dos operaciones se hacen con lápiz y dan el **filtro de Kalman**.

## Ecuación de estado y ecuación de observación

> **Imagínalo así.** Un barco sin sistema de posicionamiento global (*global positioning system*, GPS) navega por estima: sabe a qué velocidad y en qué rumbo va, así que cada hora marca en la carta dónde *debería* estar. Esa marca es cada vez menos segura, porque las corrientes lo desvían. Cuando ve un faro, toma una marcación, que también tiene error, y corrige la posición: si confía mucho en su estima, la mueve poco; si la estima ya está muy vieja, le hace caso al faro. El filtro de Kalman es ese navegante, con la regla de Bayes para decidir cuánto corregir.

**Observación 12.1** (La fábrica). **La fábrica** es Celdas Ejemplo, la fábrica ficticia de celdas de ion de litio que recorre el curso (los datos son ficticios y salen de `celdas.py` con semilla 2026). En este capítulo se mide, una vez al día durante 60 días, la **resistencia interna** de una celda en uso, en miliohmios (mΩ). La resistencia sube a medida que la celda envejece, pero cada medida del banco de pruebas tiene un error de desviación estándar 1 mΩ. Las diez primeras medidas son 18,78; 18,83; 18,30; 18,25; 18,96; 21,08; 19,10; 20,04; 18,49 y 19,81 (conjunto `resistencia`).

La resistencia real del día $t$, llamémosla $\mu_t$, no se observa: se observa $y_t$, la medida. Para seguir a $\mu_t$ hacen falta dos ecuaciones, una que diga cómo cambia el estado de un día al siguiente y otra que diga cómo se relaciona la medida con el estado.

**Definición 12.2** (modelo de espacio de estados lineal y gaussiano). Un **modelo de espacio de estados** (*state-space model*) lineal y gaussiano para un **estado** (*state*) $x_t\in\mathbb R^p$ y una **observación** $y_t\in\mathbb R^k$ es

$$
x_t=G\,x_{t-1}+w_t,\quad w_t\sim N(0,W);\qquad y_t=F\,x_t+v_t,\quad v_t\sim N(0,V),\tag{12.1}
$$

con $x_0\sim N(m_0,C_0)$ y todos los ruidos $w_t$, $v_t$ independientes entre sí y de $x_0$. La primera es la **ecuación de estado** (*state equation*) y la segunda la **ecuación de observación** (*observation equation*). El caso más simple, con $p=k=1$, $G=F=1$, $W=q$ y $V=r$, es el **nivel local** (*local level model*):

$$
\mu_t=\mu_{t-1}+\eta_t,\quad \eta_t\sim N(0,q);\qquad y_t=\mu_t+\varepsilon_t,\quad \varepsilon_t\sim N(0,r).\tag{12.2}
$$

El nivel local es un **paseo aleatorio** (*random walk*) observado con ruido. Para la celda, la fábrica usa $q=0{,}09$ (el nivel se mueve, en un día típico, unos 0,3 mΩ) y $r=1$ (cada medida se equivoca, típicamente, en 1 mΩ), y una previa vaga $\mu_0\sim N(20;\,10^2)$. Los datos se generaron con ese mismo modelo partiendo de $\mu_0=20$, así que aquí se conoce el nivel verdadero y se puede ver qué tan bien lo sigue cada método.

**Un ejemplo y un contraejemplo.** Si el estado es la posición y la velocidad de un carro, $x_t=(\text{posición},\text{velocidad})$, la ecuación $x_t=\begin{pmatrix}1&\Delta\\0&1\end{pmatrix}x_{t-1}+w_t$ dice que la posición avanza velocidad por tiempo, y un GPS que mide solo la posición tiene $F=(1\ \ 0)$: es un modelo de la definición con $p=2$ y $k=1$. En cambio, un sensor que mide el *cuadrado* de la posición, $y_t=x_t^2+v_t$, no es lineal; ahí el filtro de este capítulo ya no es exacto y se usan sus extensiones (el extendido o el *unscented*), que linealizan en cada paso.

*Diagrama: **El modelo como grafo.** Arriba, la cadena de estados ocultos $\mu_0\to\mu_1\to\mu_2\to\cdots\to\mu_{60}$: cada uno es el anterior más un ruido de varianza $q$. Abajo, las medidas $y_1,\dots,y_{60}$, cada una colgando solo de su estado. Dos supuestos se leen en el dibujo: el estado de hoy depende del pasado solo a través del de ayer (es una cadena de Markov) y la medida de hoy no depende de nada más, dado el estado de hoy.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#12-diagrama-1))

Esos dos supuestos de independencia condicional son los que hacen posible un cálculo recursivo, que no necesita recordar todo el pasado. Son, además, el primer ejemplo de una **red bayesiana** dinámica: el [cap. 13](https://aaramirez.github.io/mate-estadistica-bayesiana/13-redes-bayesianas.html) estudia en general qué independencias se leen en un grafo dirigido.

*Diagrama: **La celda en 60 días.** Las medidas, en puntos, saltan entre 18 y 25,6 mΩ. El nivel verdadero, discontinuo, apenas se mueve hasta el día 45 y después sube hasta unos 24. El nivel filtrado por Kalman, con su banda del 95 %, sigue al verdadero sin copiar el ruido de cada medida y termina en 24,3229.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#12-diagrama-2))

## El filtro de Kalman como regla de Bayes recursiva para normales (deducción)

Escribe $y_{1:t}=(y_1,\dots,y_t)$. Lo que se quiere en cada día es la posterior del estado con todo lo visto hasta ese día, $p(x_t\mid y_{1:t})$, la **distribución de filtrado** (*filtering distribution*). Sale de la de ayer en dos pasos, uno para cada ecuación.

- **Predecir.** Con la ecuación de estado, $p(x_t\mid y_{1:t-1})=\int p(x_t\mid x_{t-1})\,p(x_{t-1}\mid y_{1:t-1})\,dx_{t-1}$. Es la **previa de hoy**.
- **Corregir.** Con la ecuación de observación y la regla de Bayes, $p(x_t\mid y_{1:t})\propto p(y_t\mid x_t)\,p(x_t\mid y_{1:t-1})$. Es la **posterior de hoy**.

En la corrección se usó que $p(y_t\mid x_t,y_{1:t-1})=p(y_t\mid x_t)$: dado el estado, la medida no depende del pasado. Esas dos fórmulas valen para cualquier modelo; lo que hace especial al lineal y gaussiano es que todo se queda normal.

**Teorema 12.3** (filtro de Kalman). En el modelo [(12.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#eq:bay12-ee), si $x_{t-1}\mid y_{1:t-1}\sim N(m_{t-1},C_{t-1})$, entonces:

1. (predicción) $x_t\mid y_{1:t-1}\sim N(a_t,R_t)$ con $a_t=G\,m_{t-1}$ y $R_t=G\,C_{t-1}G^\top+W$;
2. (predictiva de la observación) $y_t\mid y_{1:t-1}\sim N(f_t,Q_t)$ con $f_t=F\,a_t$ y $Q_t=F\,R_tF^\top+V$;
3. (corrección) $x_t\mid y_{1:t}\sim N(m_t,C_t)$ con

$$
K_t=R_tF^\top Q_t^{-1},\qquad m_t=a_t+K_t\,(y_t-f_t),\qquad C_t=(I-K_tF)\,R_t.\tag{12.3}
$$

Como $x_0\sim N(m_0,C_0)$, por inducción las tres afirmaciones valen para todo $t\ge1$.

La matriz $K_t$ es la **ganancia de Kalman** (*Kalman gain*) y $v_t=y_t-f_t$ es el **error de predicción** o **innovación** (*innovation*): lo que la medida trae de nuevo frente a lo que se esperaba.

**Demostración · [Teorema 12.3](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#bay12-kalman).** La idea es que $(x_t,y_t)$, dado el pasado, es un vector normal, y la posterior es su condicional.

**Predicción.** Dado $y_{1:t-1}$, $x_t=Gx_{t-1}+w_t$ es una transformación lineal del vector normal $(x_{t-1},w_t)$, cuyas componentes son independientes: $x_{t-1}\mid y_{1:t-1}\sim N(m_{t-1},C_{t-1})$ y $w_t\sim N(0,W)$, independiente del pasado. Una transformación lineal de un normal es normal, con media $Gm_{t-1}$ y covarianza $GC_{t-1}G^\top+W$, porque las varianzas de sumandos independientes se suman.

**Conjunta de estado y observación.** Dado $y_{1:t-1}$, $y_t=Fx_t+v_t$ con $v_t$ independiente de $x_t$ y del pasado. Entonces el par $(x_t,y_t)$ es normal (es lineal en el normal $(x_t,v_t)$), con

$$
\begin{pmatrix}x_t\\y_t\end{pmatrix}\Bigm|\,y_{1:t-1}\sim N\!\left(\begin{pmatrix}a_t\\Fa_t\end{pmatrix},\begin{pmatrix}R_t&R_tF^\top\\FR_t&FR_tF^\top+V\end{pmatrix}\right),
$$

porque $\operatorname{Cov}(x_t,y_t)=\operatorname{Cov}(x_t,Fx_t+v_t)=R_tF^\top$. La marginal de $y_t$ es la afirmación 2.

**Corrección.** Para un vector normal partido en $(u,z)$ con medias $(\mu_u,\mu_z)$ y covarianzas $\Sigma_{uu},\Sigma_{uz},\Sigma_{zz}$, la condicional es $u\mid z\sim N(\mu_u+\Sigma_{uz}\Sigma_{zz}^{-1}(z-\mu_z),\ \Sigma_{uu}-\Sigma_{uz}\Sigma_{zz}^{-1}\Sigma_{zu})$, con el complemento de Schur ([Probabilidad, cap. 14](https://aaramirez.github.io/mate-probabilidad/14-normal-multivariante.html)). Con $u=x_t$, $z=y_t$: $\Sigma_{uz}\Sigma_{zz}^{-1}=R_tF^\top Q_t^{-1}=K_t$, la media es $a_t+K_t(y_t-Fa_t)$ y la covarianza $R_t-K_tFR_t=(I-K_tF)R_t$. Esa covarianza también se escribe $R_t-K_tQ_tK_t^\top$, porque $K_tQ_tK_t^\top=R_tF^\top Q_t^{-1}FR_t=K_tFR_t$. Y como $p(x_t\mid y_t,y_{1:t-1})$ es exactamente $p(x_t\mid y_{1:t})$, esa condicional es la distribución de filtrado. $\blacksquare$

∎

En el nivel local todo es escalar y la cuenta se puede hacer sin matrices. Es la misma cuenta de la normal-normal del [cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html), con la previa que da la predicción.

**Proposición 12.4** (el nivel local, a mano). En el nivel local [(12.2)](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#eq:bay12-nivel), con $\mu_{t-1}\mid y_{1:t-1}\sim N(m_{t-1},C_{t-1})$:

$$
\begin{gathered}a_t=m_{t-1},\qquad R_t=C_{t-1}+q,\qquad K_t=\frac{R_t}{R_t+r},\\ m_t=a_t+K_t(y_t-a_t),\qquad \frac1{C_t}=\frac1{R_t}+\frac1r.\end{gathered}\tag{12.4}
$$

La media filtrada es el promedio de la predicción y la medida ponderado por sus precisiones: $m_t=(1-K_t)\,a_t+K_t\,y_t$.

**Demostración · [Proposición 12.4](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#bay12-escalar).** La predicción es el teorema con $G=1$, $W=q$. Para la corrección, se completa el cuadrado en el exponente de la posterior, que es proporcional a la previa $N(a_t,R_t)$ por la verosimilitud $N(y_t;\mu_t,r)$:

$$
-\frac{(\mu_t-a_t)^2}{2R_t}-\frac{(y_t-\mu_t)^2}{2r}=-\frac12\Bigl(\frac1{R_t}+\frac1r\Bigr)\mu_t^2+\Bigl(\frac{a_t}{R_t}+\frac{y_t}{r}\Bigr)\mu_t+\text{cte}.
$$

Es el exponente de una normal con precisión $1/C_t=1/R_t+1/r$ y media $m_t=C_t(a_t/R_t+y_t/r)$. Como $C_t=R_tr/(R_t+r)$, los pesos son $C_t/R_t=r/(R_t+r)=1-K_t$ y $C_t/r=R_t/(R_t+r)=K_t$, y $m_t=(1-K_t)a_t+K_ty_t=a_t+K_t(y_t-a_t)$. $\blacksquare$

∎

**Ejemplo 12.5** (los tres primeros días de la celda). Con $m_0=20$, $C_0=100$, $q=0{,}09$ y $r=1$.

**Día 1.** $a_1=20$, $R_1=100{,}09$, $K_1=100{,}09/101{,}09=0{,}9901$. La medida es $18{,}78$, el error de predicción $-1{,}22$ y $m_1=20-0{,}9901\cdot1{,}22=18{,}7921$, con $C_1=0{,}9901$. La previa era tan vaga que la posterior casi copia la medida.

**Día 2.** $a_2=18{,}7921$, $R_2=0{,}9901+0{,}09=1{,}0801$, $K_2=1{,}0801/2{,}0801=0{,}5193$. Con $y_2=18{,}83$, $m_2=18{,}7921+0{,}5193\cdot0{,}0379=18{,}8118$ y $C_2=0{,}5193$.

**Día 3.** $a_3=18{,}8118$, $R_3=0{,}6093$, $K_3=0{,}3786$; con $y_3=18{,}30$ el error es $-0{,}5118$, $m_3=18{,}6180$ y $C_3=0{,}3786$.

En el nivel local con $r=1$ la varianza filtrada y la ganancia coinciden, $C_t=K_t\,r$: es la segunda forma de [(12.4)](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#eq:bay12-escalar).

*Diagrama: **Las tres campanas del día 3.** La previa de hoy, $N(18{,}81;\,0{,}61)$; la verosimilitud de la medida, $N(18{,}30;\,1)$, y la posterior, $N(18{,}62;\,0{,}38)$, más angosta que las dos. La flecha va de $a_3$ a $y_3$: la media posterior recorre la fracción $K_3=0{,}3786$ de ese camino. La posterior siempre queda entre las dos y más cerca de la que tiene más precisión.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#12-diagrama-4))

> **Laboratorio interactivo: Kalman paso a paso: en cada instante, la campana de la predicción (previa), la de la observación (verosimilitud) y la corregida (posterior), con la ganancia entre ellas**
>
> Avanza día por día con los botones o el deslizador. La gráfica dibuja las tres campanas del día elegido y una flecha que mide la ganancia; abajo, la serie con lo filtrado hasta ese día. La lectura repite la cuenta de [(12.4)](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#eq:bay12-escalar) con los números del día y comprueba que las precisiones se suman. Mueve $q$ y $r$: ¿qué pasa con la posterior cuando $r$ es mucho mayor que $R_t$?
>
> Día 1: la previa N(20; 100,09) es casi plana y la posterior se pega a la medida (K ≈ 0,99). Avanza: la previa se angosta, la ganancia baja a 0,2584 y la posterior queda a un cuarto del camino entre la previa y la medida. Sube r y mira cómo la posterior se queda más cerca de la previa.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#12-lab-3

## Predicción, corrección y la ganancia de Kalman

La ganancia resume la negociación entre el modelo y el dato. En el nivel local, $K_t=R_t/(R_t+r)$ está entre 0 y 1: vale casi 1 cuando la predicción es muy incierta frente a la medida ($R_t\gg r$) y casi 0 cuando la medida es muy ruidosa ($r\gg R_t$). Con $K_t=1$ el filtro copia la medida; con $K_t=0$ la ignora.

*Diagrama: **El ciclo predecir-corregir.** ① La posterior de ayer. ② Predecir con la ecuación de estado: la media se queda y la varianza crece en $q$; esa es la previa de hoy. ③ Llega $y_t$: el error de predicción $v_t$ y su varianza $F_t=R_t+r$. ④ La ganancia $K_t=R_t/F_t$. ⑤ Corregir: la media se mueve $K_t$ veces el error y la varianza se encoge por $1-K_t$. Con $t\leftarrow t+1$ se vuelve a empezar. Si el dato falta, se saltan ③ y ④.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#12-diagrama-3))

¿Qué pasa con la ganancia a la larga? En el ejemplo bajó de 0,9901 a 0,5193 y 0,3786. No depende de los datos, solo de $q$, $r$ y $C_0$, así que su camino se puede estudiar aparte.

**Proposición 12.6** (ganancia estacionaria del nivel local). En el nivel local con $q>0$, $r>0$ y cualquier $C_0\ge0$, la varianza filtrada $C_t$ converge al único punto fijo positivo de $g(C)=(C+q)\,r/(C+q+r)$,

$$
C^*=\frac{-q+\sqrt{q^2+4qr}}{2},\qquad K^*=\frac{C^*+q}{C^*+q+r}=\frac{C^*}{r}.\tag{12.5}
$$

La ganancia estacionaria solo depende del cociente $\lambda=q/r$: $K^*=(-\lambda+\sqrt{\lambda^2+4\lambda})/2$.

**Demostración · [Proposición 12.6](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#bay12-estacionaria).** Por [(12.4)](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#eq:bay12-escalar), $C_t=R_tr/(R_t+r)$ con $R_t=C_{t-1}+q$, es decir, $C_t=g(C_{t-1})$. **Punto fijo.** $C=g(C)$ equivale a $C(C+q+r)=(C+q)r$, o sea $C^2+qC-qr=0$, cuya única raíz positiva es $C^*$. **Convergencia.** $g'(C)=r^2/(C+q+r)^2$, que está en $(0,1)$ para $C\ge0$ porque $q>0$; más aún, $g'(C)\le r^2/(q+r)^2=:\rho<1$. Por el teorema del valor medio, $|C_t-C^*|=|g(C_{t-1})-g(C^*)|\le\rho\,|C_{t-1}-C^*|$, y $|C_t-C^*|\le\rho^t|C_0-C^*|\to0$. **Ganancia.** $K^*=R^*/(R^*+r)$ con $R^*=C^*+q$, y como $C^*=R^*r/(R^*+r)=K^*r$, $K^*=C^*/r$. Dividiendo la ecuación del punto fijo entre $r^2$ queda $(C^*/r)^2+\lambda(C^*/r)-\lambda=0$, que da la fórmula en $\lambda$. $\blacksquare$

∎

Para la celda, $\sqrt{0{,}0081+0{,}36}=0{,}6067$ y $C^*=(-0{,}09+0{,}6067)/2=0{,}2584$, así que $K^*=0{,}2584$: en régimen, cada medida nueva pesa una cuarta parte y lo acumulado, tres cuartas partes. Hacia el día 10 la ganancia ya es 0,2599 y desde ahí no cambia en el cuarto decimal. Es un **promedio móvil exponencial** (*exponential moving average*) con peso 0,2584: el filtro de Kalman estacionario del nivel local es exactamente el suavizado exponencial simple de los pronósticos, con el peso elegido por el modelo y no a ojo.

*Diagrama: **La ganancia se estabiliza.** Izquierda: $K_t$ día a día, desde 0,9901 hasta la línea discontinua de 0,2584. Derecha: la recursión $C_t=g(C_{t-1})$ contra la diagonal; la escalera que sale de $C_1=0{,}99$ baja al punto fijo 0,2584 en pocos pasos. La curva es cóncava y está debajo de la diagonal a la derecha del punto fijo: por eso la convergencia es rápida y monótona.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#12-diagrama-5))

> **Laboratorio interactivo: Sigue a un objeto con observaciones ruidosas: mueve el ruido del proceso y el de la medición y mira la ganancia de Kalman y la banda de incertidumbre**
>
> Elige la celda de la fábrica o un objeto simulado (un nivel local con $q=0{,}09$ y $r=1$; «Otra semilla» cambia la trayectoria y muestra la semilla). Mueve las varianzas que el filtro *cree* que tienen el proceso y la medición. La gráfica dibuja las medidas, el nivel verdadero, el filtrado con su banda y, abajo, la ganancia día a día con su valor estacionario. La lectura da $K^*$, el ancho final de la banda, la log-verosimilitud y el error frente al nivel verdadero. Duplica $q$ y $r$ a la vez: ¿cambia la ganancia?, ¿y la banda?
>
> Lleva q casi a cero: el filtro se vuelve el promedio de todo lo visto y no sigue la subida del final. Súbelo mucho: la ganancia se acerca a 1 y el filtro copia cada medida con su ruido. Lo que importa es el cociente q/r.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#12-lab-1

Un detalle útil: si un día no hay medida, el paso de corrección simplemente no se hace, $m_t=a_t$ y $C_t=R_t$, y la varianza crece $q$ por cada día de hueco. Con la celda, si se borran los días 20 a 29, la varianza pasa de 0,2584 a $0{,}2584+10\cdot0{,}09=1{,}1584$ el día 29, y al volver los datos baja a 0,5552 el día 30 y a 0,2686 el día 35. Pronosticar es lo mismo: filtrar con los datos futuros «faltantes».

> **Laboratorio interactivo: Datos faltantes: borra observaciones de la serie y mira la banda del estado abrirse en el hueco y cerrarse al volver los datos**
>
> Toca cualquier punto para borrarlo o devolverlo, o usa los botones: un hueco de diez días, los últimos diez (eso es pronosticar) o uno de cada tres. La banda del filtrado se abre en cada hueco y la media se queda quieta; la línea del suavizado, en cambio, cruza el hueco uniendo los dos lados. La lectura da el día con la banda más ancha, la ganancia al volver los datos y la log-verosimilitud con las medidas que quedan.
>
> Toca o haz clic en cualquier punto para borrarlo o devolverlo. En un hueco el filtro solo predice: la media se queda quieta y la varianza crece q por día. Al volver los datos, la primera medida pesa mucho (la ganancia sube) y la banda se cierra en pocos días.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#12-lab-5

## La verosimilitud por descomposición del error de predicción

Si $q$ y $r$ no se conocen, hay que estimarlos, y para eso hace falta la verosimilitud $p(y_{1:n}\mid q,r)$, con los estados integrados. Integrar 60 estados a mano sería imposible; el filtro lo hace de paso.

**Teorema 12.7** (descomposición del error de predicción). En el modelo [(12.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#eq:bay12-ee) con parámetros $\theta$ (las matrices $G,F,W,V$ y la previa de $x_0$),

$$
\begin{aligned}\log p(y_{1:n}\mid\theta)&=\sum_{t=1}^n\log p(y_t\mid y_{1:t-1},\theta)\\&=-\frac12\sum_{t=1}^n\Bigl[k\log(2\pi)+\log\det Q_t+v_t^\top Q_t^{-1}v_t\Bigr],\end{aligned}\tag{12.6}
$$

donde $v_t=y_t-f_t$ y $Q_t$ son el error de predicción y su covarianza que calcula el filtro. En el nivel local, $Q_t=F_t=R_t+r$ y cada término es $-\frac12[\log(2\pi F_t)+v_t^2/F_t]$.

**Demostración · [Teorema 12.7](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#bay12-dep).** La primera igualdad es la regla de la cadena para densidades: $p(y_{1:n})=p(y_1)\,p(y_2\mid y_1)\cdots p(y_n\mid y_{1:n-1})$, con $p(y_1\mid y_{1:0})=p(y_1)$. Por la afirmación 2 del [Teorema 12.3](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#bay12-kalman), cada factor es la densidad normal $N(y_t;f_t,Q_t)$ en $\mathbb R^k$, cuyo logaritmo es $-\frac12[k\log2\pi+\log\det Q_t+(y_t-f_t)^\top Q_t^{-1}(y_t-f_t)]$. Sumando sale [(12.6)](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#eq:bay12-dep). $\blacksquare$

∎

Es la misma idea del [cap. 6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html): la verosimilitud marginal es el producto de las predictivas secuenciales. Aquí los estados son los «parámetros» integrados y el filtro hace la integral. Para la celda, con $q=0{,}09$ y $r=1$, la suma de los 60 términos es $\log p(y_{1:60})=-97{,}281$. El primer término, $-\frac12[\log(2\pi\cdot101{,}09)+1{,}22^2/101{,}09]=-3{,}234$, es grande porque la previa vaga predice mal el primer día.

*Diagrama: **Los errores de predicción y su banda.** Las 60 innovaciones $v_t$ con la banda $\pm1{,}96\sqrt{F_t}$. El primero cae en una banda enorme; después la banda queda en $\pm2{,}28$. Si el modelo es correcto, las innovaciones son independientes y normales: unas 3 de 60 deberían salirse. Se salen 5, y varias son del final, cuando el nivel sube más rápido de lo que $q=0{,}09$ prevé: la verosimilitud lo cobra.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#12-diagrama-6))

Con la verosimilitud en la mano, $q$ se puede estimar por máxima verosimilitud o con Bayes. Fijando $r=1$, la curva $\ell(q)=\log p(y_{1:60}\mid q)$ tiene su máximo en $\hat q=0{,}169$, con $\ell=-96{,}409$; estimando los dos, el máximo está en $\hat q=0{,}1829$ y $\hat r=0{,}8579$, con $\ell=-96{,}187$. Los datos piden un nivel algo más movedizo que el 0,09 de la fábrica, por la subida del final.

> **Laboratorio interactivo: Verosimilitud por error de predicción: mueve la varianza del ruido y mira la log-verosimilitud dibujar su curva y su máximo**
>
> Mueve $q$ y $r$. Arriba, la curva $\ell(q)$ con $r$ fijo, su máximo y el punto del $q$ elegido; abajo, los 60 errores de predicción con su banda, en el color de la previa los que se salen. La lectura parte $\ell$ en sus dos piezas: $-\frac12\sum\log(2\pi F_t)$, que castiga las bandas anchas, y $-\frac12\sum v_t^2/F_t$, que castiga los errores grandes. El máximo es el punto donde las dos se equilibran.
>
> Cada punto de la curva es una pasada completa del filtro: la suma de los 60 términos −½[log(2πFₜ) + vₜ²/Fₜ]. Con q chico los errores del final se salen de la banda (el filtro no sigue la subida); con q grande la banda se ensancha y cada término paga el log Fₜ.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#12-lab-4

## Suavizado de Rauch-Tung-Striebel

El filtrado del día 30 usa los días 1 a 30. Pero cuando la serie ya terminó, la mejor estimación del día 30 usa también los días 31 a 60: es la **distribución de suavizado** (*smoothing distribution*) $p(x_t\mid y_{1:n})$. Rauch, Tung y Striebel (1965) dieron la recursión que la calcula hacia atrás, reusando lo que guardó el filtro.

**Proposición 12.8** (suavizado de Rauch-Tung-Striebel). Sea $x_t\mid y_{1:n}\sim N(s_t,S_t)$, con $s_n=m_n$ y $S_n=C_n$. Para $t=n-1,\dots,1$,

$$
\begin{gathered}J_t=C_tG^\top R_{t+1}^{-1},\qquad s_t=m_t+J_t\,(s_{t+1}-a_{t+1}),\\ S_t=C_t+J_t\,(S_{t+1}-R_{t+1})\,J_t^\top.\end{gathered}\tag{12.7}
$$

**Demostración · [Proposición 12.8](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#bay12-rts).** La idea es condicionar en el estado de mañana, que resume todo el futuro. **Paso 1.** Dado $x_{t+1}$, el estado $x_t$ no depende de $y_{t+1:n}$: en el grafo, el futuro solo se conecta con $x_t$ a través de $x_{t+1}$. Así que $p(x_t\mid x_{t+1},y_{1:n})=p(x_t\mid x_{t+1},y_{1:t})$. **Paso 2.** Dado $y_{1:t}$, el par $(x_t,x_{t+1})$ es normal con medias $(m_t,a_{t+1})$, covarianzas $C_t$ y $R_{t+1}$ y $\operatorname{Cov}(x_t,x_{t+1})=\operatorname{Cov}(x_t,Gx_t+w_{t+1})=C_tG^\top$. La condicional normal da $x_t\mid x_{t+1},y_{1:t}\sim N(m_t+J_t(x_{t+1}-a_{t+1}),\ C_t-J_tR_{t+1}J_t^\top)$. **Paso 3.** Se promedia sobre $x_{t+1}\mid y_{1:n}\sim N(s_{t+1},S_{t+1})$. Por la esperanza total, $s_t=m_t+J_t(s_{t+1}-a_{t+1})$. Por la varianza total, $S_t=C_t-J_tR_{t+1}J_t^\top+J_tS_{t+1}J_t^\top$, que es [(12.7)](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#eq:bay12-rts). La mezcla de normales con media lineal en $x_{t+1}$ y varianza fija, con $x_{t+1}$ normal, es normal. $\blacksquare$

∎

En el nivel local, $J_t=C_t/R_{t+1}$. Para la celda, la varianza suavizada baja a 0,1483 en el medio de la serie, contra 0,2584 de la filtrada: tener datos a los dos lados vale casi como duplicar la información. En el último día coinciden, porque no hay futuro. Frente al nivel verdadero, el error cuadrático medio de las medidas crudas es 1,04 mΩ; el del filtrado, 0,66, y el del suavizado, 0,42.

*Diagrama: **Filtrado contra suavizado.** Arriba, los dos niveles junto al verdadero: el suavizado es más liso y «ve venir» la subida del final, porque usa los días que siguen. Abajo, sus varianzas: la filtrada se queda en 0,2584 y la suavizada baja a 0,1483 en el medio y sube a 0,2584 en el último día.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#12-diagrama-8))

> **Laboratorio interactivo: Filtrado frente a suavizado sobre la misma serie**
>
> Enciende o apaga cada banda y mueve $q$. El deslizador del día marca un instante: la lectura compara lo que sabía el filtro ese día con lo que dice el suavizado al final, con sus varianzas. Abajo, las dos varianzas día a día. Ve al día 45 y compara los dos niveles con el verdadero. ¿En qué día el suavizado no puede ganarle al filtrado?
>
> El filtrado del día t solo sabe lo que pasó hasta el día t; el suavizado sabe los 60 días. Mira el día 45: el filtrado todavía no «cree» la subida, el suavizado ya la ve venir. En el día 60 coinciden: no hay futuro que agregar.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#12-lab-2

### Práctica (en la terminal): El filtro de Kalman en NumPy y en statsmodels

Vas a programar el filtro y el suavizado del nivel local en NumPy y a comparar sus números con los de `statsmodels.tsa.UnobservedComponents`. Trabaja en la carpeta `estadistica-bayesiana` del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html), con el entorno activado:

```
# Windows
cd $HOME\estadistica-bayesiana
.venv\Scripts\activate

# macOS y Linux
cd ~/estadistica-bayesiana
source .venv/bin/activate
```

1. Guarda este programa como `kalman_nivel.py` en la carpeta.

```
"""El filtro de Kalman del nivel local en NumPy, comparado con statsmodels.

Uso: python kalman_nivel.py   (en la carpeta estadistica-bayesiana, junto a celdas.py)
"""
import warnings

import matplotlib.pyplot as plt
import numpy as np
import statsmodels.api as sm
from celdas import cargar

warnings.filterwarnings("ignore")
d = cargar("resistencia")
y = d["medida"].to_numpy()
q, r = 0.09, 1.0          # varianzas del ruido del nivel y de la medición
m0, C0 = 20.0, 100.0      # previa del nivel en el día 0: N(20; 10²)

def kalman(y, q, r, m0, C0):
    """Filtro de Kalman del nivel local: devuelve a, R (predichos), m, C (filtrados) y la log-verosimilitud."""
    n = len(y)
    a, R, m, C = (np.empty(n) for _ in range(4))
    mt, Ct, ll = m0, C0, 0.0
    for t in range(n):
        a[t], R[t] = mt, Ct + q                 # predicción: la previa del día t
        F = R[t] + r                            # varianza del error de predicción
        v = y[t] - a[t]                         # error de predicción (innovación)
        ll += -0.5 * (np.log(2 * np.pi * F) + v**2 / F)
        K = R[t] / F                            # ganancia de Kalman
        mt, Ct = a[t] + K * v, (1 - K) * R[t]   # corrección: la posterior del día t
        m[t], C[t] = mt, Ct
    return a, R, m, C, ll

def rts(a, R, m, C):
    """Suavizado de Rauch-Tung-Striebel, de atrás hacia adelante."""
    s, S = m.copy(), C.copy()
    for t in range(len(m) - 2, -1, -1):
        J = C[t] / R[t + 1]
        s[t] = m[t] + J * (s[t + 1] - a[t + 1])
        S[t] = C[t] + J**2 * (S[t + 1] - R[t + 1])
    return s, S

a, R, m, C, ll = kalman(y, q, r, m0, C0)
s, S = rts(a, R, m, C)
print(f"NumPy:       nivel filtrado final {m[-1]:.4f}, varianza {C[-1]:.4f}, log-verosimilitud {ll:.3f}")

# statsmodels con la misma previa: el estado inicial de statsmodels es el del día 1, N(20; 100 + q)
mod = sm.tsa.UnobservedComponents(y, level="llevel", loglikelihood_burn=0)
mod.ssm.initialize_known(np.array([m0]), np.array([[C0 + q]]))
res = mod.smooth([r, q])  # parámetros en el orden de mod.param_names: sigma2.irregular, sigma2.level
print(f"statsmodels: nivel filtrado final {res.filtered_state[0, -1]:.4f}, "
      f"varianza {res.filtered_state_cov[0, 0, -1]:.4f}, log-verosimilitud {res.llf:.3f}")
print("Diferencia máxima, filtrado:", np.abs(res.filtered_state[0] - m).max())
print("Diferencia máxima, suavizado:", np.abs(res.smoothed_state[0] - s).max())

# Lo que hace statsmodels si no se le dice nada: previa difusa y sin el primer día en la verosimilitud
por_omision = sm.tsa.UnobservedComponents(y, level="llevel")
r0 = por_omision.smooth([r, q])
print(f"Por omisión (difusa): nivel final {r0.filtered_state[0, -1]:.4f}, log-verosimilitud {r0.llf:.3f}")
ajuste = por_omision.fit(disp=False)
print("Máxima verosimilitud:", {k: round(float(v), 4) for k, v in zip(por_omision.param_names, ajuste.params)},
      f"log-verosimilitud {ajuste.llf:.3f}")

dias = d["dia"]
plt.plot(dias, y, "o", ms=3, color="gray", label="medida")
plt.plot(dias, d["nivel_verdadero"], "k--", lw=1, label="nivel verdadero")
plt.plot(dias, m, label="filtrado")
plt.fill_between(dias, m - 1.96 * np.sqrt(C), m + 1.96 * np.sqrt(C), alpha=0.2)
plt.plot(dias, s, label="suavizado (RTS)")
plt.xlabel("día")
plt.ylabel("resistencia interna (mΩ)")
plt.legend()
plt.title("Nivel local con q = 0,09 y r = 1")
plt.savefig("kalman_nivel.png", dpi=120)
plt.show()
```

2. Ejecútalo (tarda unos segundos):

```
python kalman_nivel.py
```

**Qué observar:** las dos primeras líneas coinciden: nivel filtrado final 24,3229, varianza 0,2584 y log-verosimilitud −97,281, y las diferencias máximas del filtrado y del suavizado son del orden de $10^{-9}$. Para que coincidan hubo que decirle dos cosas a statsmodels. Su estado inicial es el del día 1, no el del día 0, así que la previa equivalente es $N(20;\,100{,}09)$. Y por omisión deja fuera de la verosimilitud el primer día (`loglikelihood_burn=1`), porque usa una previa **difusa aproximada** (varianza $10^6$): así, con los mismos $q$ y $r$, el nivel final es el mismo, 24,3229 (la previa se olvida en pocos días), pero la log-verosimilitud es −94,052, que no incluye el término de −3,234 del día 1. Con `fit()`, statsmodels además estima las dos varianzas por máxima verosimilitud: $r=0{,}8578$ y $q=0{,}183$, con log-verosimilitud −92,956. Son los valores que pide la subida del final, no los $0{,}09$ y $1$ de la fábrica, y la log-verosimilitud de nuevo omite el primer día. La gráfica muestra el filtrado con su banda y el suavizado, más liso.

## Estimación bayesiana de modelos macroeconómicos de equilibrio general: previas y posteriores de sus parámetros

Los bancos centrales usan **modelos dinámicos estocásticos de equilibrio general** (*dynamic stochastic general equilibrium*, DSGE): sistemas de ecuaciones en los que hogares, empresas y banco central deciden con expectativas sobre el futuro, sujetos a choques de productividad, de demanda o de política. La macroeconomía de esos modelos es de [Econometría](https://aaramirez.github.io/mate-econometria/temario.html) (en preparación); aquí interesa su estadística, que es la de este capítulo.

La receta, que Smets y Wouters (2003, 2007) popularizaron y que hoy se usa en muchos bancos centrales, tiene cuatro piezas:

1. **De modelo a espacio de estados.** El modelo se linealiza alrededor de su equilibrio y se resuelve; la solución es de la forma $x_t=G(\theta)x_{t-1}+w_t$, con matrices que dependen de los parámetros estructurales $\theta$ (paciencia de los hogares, rigidez de precios, reacción del banco central a la inflación). Las series observadas (producto, inflación, tasa de interés) son $y_t=F\,x_t+v_t$.
2. **Verosimilitud con Kalman.** Para cada $\theta$, el filtro da $\log p(y_{1:n}\mid\theta)$ por [(12.6)](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#eq:bay12-dep).
3. **Previas.** Cada parámetro recibe una previa con lo que se sabe de estudios microeconómicos y de otros países: betas para los que viven en $(0,1)$, gammas o gammas inversas para las varianzas, normales para las elasticidades. Las previas no son un adorno: con 20 o 30 parámetros y unas pocas series trimestrales, varios parámetros están mal identificados por la verosimilitud sola, y la previa los ancla. Comparar la previa con la posterior de cada parámetro dice cuáles aprendió de los datos.
4. **Posterior con Monte Carlo por cadenas de Markov** (*Markov chain Monte Carlo*, MCMC). Se busca la moda de $\log p(y\mid\theta)+\log\pi(\theta)$, se aproxima la curvatura ahí (como la aproximación de Laplace del [cap. 5](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html)) y se corre un Metropolis de paseo aleatorio con propuestas de esa forma (el algoritmo es de [Simulación](https://aaramirez.github.io/mate-simulacion/temario.html); su diagnóstico, del [cap. 7](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html)). Cada paso de la cadena cuesta una pasada del filtro.

*Diagrama: **Cómo se estima un DSGE con Bayes.** ① El modelo con expectativas y parámetros $\theta$; ② linealizar y resolver, que deja un espacio de estados $x_t=G(\theta)x_{t-1}+w_t$; ③ el filtro de Kalman da $\log p(y\mid\theta)$; ④ se multiplica por la previa; ⑤ se busca la moda; ⑥ Metropolis de paseo aleatorio alrededor de la moda; ⑦ posterior de $\theta$ y verosimilitud marginal, para comparar con un modelo rival. Arriba a la derecha, la versión en pequeño de este capítulo: $\theta=q$ en el nivel local.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#12-diagrama-10))

**Ejemplo 12.9** (la receta, en pequeño, con la celda). Toma $\theta=q$, deja $r=1$ y dale a $q$ una previa $\text{Gamma}(2,\,20)$ (forma y tasa): media 0,10 y moda 0,05, un nivel que se mueve «unas décimas por día». La posterior es $\pi(q\mid y)\propto p(y_{1:60}\mid q)\,\pi(q)$, con la verosimilitud del filtro. En una dimensión no hace falta MCMC: una malla fina de 6000 puntos en $(0;\,1{,}5]$ basta. La posterior tiene moda 0,1215, media 0,1476 e intervalo creíble del 95 % de colas iguales $(0{,}0663;\,0{,}2800)$; la probabilidad posterior de que $q$ supere el 0,09 de la fábrica es 0,874. La previa tiraba hacia valores chicos y los datos hacia el máximo de verosimilitud, 0,169: la moda posterior queda entre los dos, como siempre.

*Diagrama: **Verosimilitud y posterior de $q$.** Izquierda: la log-verosimilitud del nivel local como función de $q$ con $r=1$, con su máximo en 0,169 ($-96{,}409$) y el punto $q=0{,}09$ ($-97{,}281$). Derecha: la previa $\text{Gamma}(2,20)$ y la posterior, más angosta y corrida a la derecha, con media 0,1476 e intervalo $(0{,}0663;\,0{,}2800)$.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#12-diagrama-7))

Con 30 parámetros en lugar de uno la malla es imposible, y por eso Dynare (que corre en Octave o MATLAB) hace la búsqueda de la moda y el Metropolis por su cuenta, a partir de un archivo con las ecuaciones del modelo y las previas. Los diagnósticos de la cadena son los mismos de siempre: trazas, $\hat R$ y tamaño efectivo.

## Comparar modelos dinámicos con la verosimilitud marginal frente a un VAR (el VAR está en Econometría)

Con los parámetros fijos, [(12.6)](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#eq:bay12-dep) ya es una **verosimilitud marginal** (evidencia) en el sentido del [cap. 6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html): los estados están integrados. Cuando los parámetros también son inciertos, la evidencia del modelo $M$ integra además sobre ellos, $m(y\mid M)=\int p(y\mid\theta,M)\,\pi(\theta\mid M)\,d\theta$, y dos modelos se comparan con el factor de Bayes.

**Ejemplo 12.10** (¿se mueve la resistencia?). Compara $M_0$: el nivel es constante ($q=0$), contra $M_1$: el nivel local con $q\sim\text{Gamma}(2,20)$, ambos con $r=1$ y la previa $N(20;10^2)$. Con $q=0$ el filtro da $\log m_0=-174{,}298$: un nivel fijo no puede explicar la subida final. Integrando la verosimilitud contra la previa de $q$ en la malla del ejemplo anterior, $\log m_1=-97{,}296$, muy cerca de la log-verosimilitud en $q=0{,}09$. El factor de Bayes es $\log B_{10}=77{,}0$: la evidencia de que la resistencia se mueve es abrumadora.

En macroeconomía, el rival natural de un DSGE es un **vector autorregresivo** (*vector autoregression*, VAR), $y_t=c+A_1y_{t-1}+\dots+A_py_{t-p}+e_t$, que no trae teoría económica: solo dice que cada serie depende de los rezagos de todas. Un VAR con muchas series y rezagos tiene cientos de coeficientes, y su versión bayesiana usa previas que los encogen hacia un paseo aleatorio, como la de Minnesota (Litterman, 1986); con previas conjugadas de ese tipo, su verosimilitud marginal tiene fórmula cerrada. La pregunta «¿la teoría del DSGE ayuda a pronosticar, o un VAR flexible lo hace mejor?» se responde comparando $\log m(y)$ de los dos con los mismos datos: Smets y Wouters (2007) encontraron que su modelo competía en verosimilitud marginal con VAR bayesianos de la misma dimensión. Como siempre con la evidencia, la comparación es sensible a las previas, y el [cap. 6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html) explica por qué: la paradoja de Lindley también vive aquí. Los VAR y su identificación son de [Econometría](https://aaramirez.github.io/mate-econometria/temario.html); los modelos autorregresivos integrados de medias móviles (*autoregressive integrated moving average*, ARIMA) y el espacio de estados clásico, de [Series de tiempo](https://aaramirez.github.io/mate-series-de-tiempo/temario.html).

> **En la práctica.** **Kalman en el bolsillo, en el carro y en la batería.** El filtro nació para la navegación: Kalman lo publicó en 1960 y la NASA lo usó en la computadora de guía de las misiones Apolo para combinar la navegación inercial con las medidas desde tierra. Hoy está en cada receptor GPS, en los teléfonos que mezclan el acelerómetro con el giroscopio, en los robots y en los drones. En una batería, el **sistema de gestión de baterías** (*battery management system*, BMS) estima el **estado de carga** (*state of charge*, SoC), que no se mide directo: la ecuación de estado cuenta la carga que entra y sale (el conteo de culombios) y la de observación relaciona el voltaje en bornes con el estado de carga y la resistencia interna; como esa relación no es lineal, se usa el filtro de Kalman **extendido**, que linealiza en cada paso (Plett, 2004). La resistencia interna de este capítulo es, de hecho, uno de los estados que esos sistemas siguen para medir el envejecimiento. En el software estadístico, el filtro está en `statsmodels.tsa.UnobservedComponents` y `statsmodels.tsa.statespace`, en el paquete `KFAS` de R y en `pykalman`; para los DSGE, en Dynare.

*Diagrama: **El filtro dentro del BMS.** A la izquierda, la batería con sus sensores de corriente, voltaje y temperatura. En el centro, el modelo de espacio de estados: la ecuación de estado cuenta la carga y la de observación da el voltaje a partir de la curva de voltaje en circuito abierto (*open circuit voltage*, OCV) menos la caída en la resistencia interna $R_0$. El filtro de Kalman extendido combina las dos y entrega el estado de carga con su incertidumbre, que usan el indicador de autonomía, el control de carga y las alarmas.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#12-diagrama-9))

## Ejercicios

**Ejercicio 12.1** ★☆☆. Con $q=0{,}09$ y $r=1$, el filtro de la celda da $m_9=19{,}2065$ y $C_9=0{,}2611$. Calcula $a_{10}$, $R_{10}$, $K_{10}$, $m_{10}$ y $C_{10}$ con la medida $y_{10}=19{,}81$.

**Pista.** $a_{10}=m_9$, $R_{10}=C_9+q$ y $K_{10}=R_{10}/(R_{10}+r)$.

**Solución.** $a_{10}=19{,}2065$, $R_{10}=0{,}3511$, $K_{10}=0{,}3511/1{,}3511=0{,}2599$, $m_{10}=19{,}2065+0{,}2599\cdot(19{,}81-19{,}2065)=19{,}2065+0{,}1569=19{,}3634$ y $C_{10}=(1-0{,}2599)\cdot0{,}3511=0{,}2599$.

**Ejercicio 12.2** ★☆☆. Calcula la ganancia estacionaria del nivel local con $q=0{,}25$ y $r=1$, y con $q=2{,}5$ y $r=10$. ¿Por qué salen iguales?

**Pista.** Usa [(12.5)](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#eq:bay12-estacionaria) en la forma con $\lambda=q/r$.

**Solución.** En los dos casos $\lambda=0{,}25$: $K^*=(-0{,}25+\sqrt{0{,}0625+1})/2=(-0{,}25+1{,}0308)/2=0{,}3904$. La ganancia depende solo del cociente: multiplicar las dos varianzas por lo mismo cambia el ancho de las bandas, no el peso de cada medida.

**Ejercicio 12.3** ★★☆. Demuestra que en el nivel local con $q=0$ y previa $N(m_0,C_0)$, el filtro da la posterior normal-normal del [cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html) para una media constante: $1/C_t=1/C_0+t/r$ y $m_t=C_t(m_0/C_0+\sum_{s\le t}y_s/r)$. ¿Qué pasa con la ganancia cuando $t\to\infty$?

**Pista.** Con $q=0$, $R_t=C_{t-1}$; usa la forma en precisiones de [(12.4)](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#eq:bay12-escalar) e inducción.

**Solución.** Con $q=0$, $1/C_t=1/R_t+1/r=1/C_{t-1}+1/r$, y por inducción $1/C_t=1/C_0+t/r$. Para la media, $m_t/C_t=a_t/R_t+y_t/r=m_{t-1}/C_{t-1}+y_t/r$, y por inducción $m_t/C_t=m_0/C_0+\sum_{s\le t}y_s/r$. La ganancia es $K_t=C_t/r=1/(r/C_0+t)\to0$: con un nivel fijo, cada medida nueva pesa cada vez menos, como en un promedio. Por eso un filtro con $q=0$ no puede seguir la subida de la celda.

**Ejercicio 12.4** ★★☆. Demuestra que en el nivel local $C_t<\min(R_t,r)$ para todo $t$: la posterior es más precisa que la previa y que la medida sola.

**Pista.** $1/C_t=1/R_t+1/r$.

**Solución.** Como $1/C_t=1/R_t+1/r$ con los dos sumandos positivos, $1/C_t>1/R_t$ y $1/C_t>1/r$, es decir, $C_t<R_t$ y $C_t<r$.

**Ejercicio 12.5** ★★☆. Si faltan las medidas de los días $t+1,\dots,t+k$, demuestra que $m_{t+k}=m_t$ y $C_{t+k}=C_t+kq$. Con $C_{19}=0{,}2584$ y $q=0{,}09$, ¿cuál es la varianza el día 29 si faltan los días 20 a 29?

**Pista.** Sin dato, el paso de corrección no se hace: $m_s=a_s$ y $C_s=R_s$.

**Solución.** Sin dato, $m_s=a_s=m_{s-1}$ y $C_s=R_s=C_{s-1}+q$; por inducción, $m_{t+k}=m_t$ y $C_{t+k}=C_t+kq$. El día 29: $0{,}2584+10\cdot0{,}09=1{,}1584$, y la banda del 95 % es $\pm1{,}96\sqrt{1{,}1584}=\pm2{,}11$ mΩ.

**Ejercicio 12.6** ★★☆. Comprueba con [(12.6)](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#eq:bay12-dep) que el primer término de la log-verosimilitud de la celda es $-3{,}234$, y explica con eso la diferencia entre −97,281 y la log-verosimilitud que da statsmodels con su inicialización difusa por omisión, −94,052.

**Pista.** El día 1, $v_1=18{,}78-20$ y $F_1=100{,}09+1$.

**Solución.** $-\frac12[\log(2\pi\cdot101{,}09)+1{,}22^2/101{,}09]=-\frac12[6{,}4539+0{,}0147]=-3{,}234$. Los otros 59 términos suman $-97{,}281+3{,}234=-94{,}047$. statsmodels, por omisión, no cuenta el primer día (lo «quema» porque con una previa difusa su término no significa nada) y usa una previa de varianza $10^6$ en lugar de 100, que cambia un poco los días 2 y 3: por eso da −94,052 y no −94,047.

**Ejercicio 12.7** ★★★. Demuestra que la varianza suavizada nunca supera a la filtrada: $S_t\le C_t$ en el nivel local.

**Pista.** Por inducción hacia atrás: $S_n=C_n\le R_n$. Si $S_{t+1}\le C_{t+1}$, compara $S_{t+1}$ con $R_{t+1}$.

**Solución.** Por [(12.7)](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#eq:bay12-rts), $S_t=C_t+J_t^2(S_{t+1}-R_{t+1})$, así que basta ver que $S_{t+1}\le R_{t+1}$. Para $t+1=n$, $S_n=C_n<R_n$ por el ejercicio 4. Si $S_{t+1}\le C_{t+1}$ (hipótesis inductiva hacia atrás), entonces $S_{t+1}\le C_{t+1}<R_{t+1}$, y $S_t\le C_t$. La igualdad solo ocurre en $t=n$.

**Ejercicio 12.8** ★★★. El **modelo de tendencia lineal local** tiene nivel $\mu_t$ y pendiente $\beta_t$: $\mu_t=\mu_{t-1}+\beta_{t-1}+\eta_t$, $\beta_t=\beta_{t-1}+\zeta_t$, $y_t=\mu_t+\varepsilon_t$. Escríbelo en la forma [(12.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#eq:bay12-ee) y di qué cambiaría en el filtro para la celda si la fábrica creyera que la resistencia sube a ritmo constante.

**Pista.** El estado es $x_t=(\mu_t,\beta_t)^\top$.

**Solución.** $G=\begin{pmatrix}1&1\\0&1\end{pmatrix}$, $F=(1\ \ 0)$, $W=\operatorname{diag}(q_\mu,q_\beta)$ y $V=r$. La predicción $a_t=Gm_{t-1}$ ahora suma la pendiente estimada al nivel: después de algunos días de subida, el filtro predice que seguirá subiendo y no se queda atrás como el nivel local. En statsmodels es `level="lltrend"`.

**Ejercicio 12.9** ★★★. Demuestra que el filtro de Kalman estacionario del nivel local es un suavizado exponencial: $a_{t+1}=K^*y_t+(1-K^*)\,a_t$. ¿Qué peso usaría el suavizado exponencial «óptimo» para la celda?

**Pista.** En el nivel local $a_{t+1}=m_t$.

**Solución.** $a_{t+1}=m_t=a_t+K^*(y_t-a_t)=K^*y_t+(1-K^*)a_t$, que es la recursión del suavizado exponencial simple con peso $K^*$. Para la celda, $K^*=0{,}2584$. Así, el suavizado exponencial es óptimo (en error cuadrático) exactamente cuando los datos vienen de un nivel local, y su peso lo fija $q/r$.

## Con la IA

### Prompt para la IA: ¿Qué modelo de espacio de estados le pongo?

```
Te voy a describir una serie que mido con ruido (qué es, cada cuánto la mido, qué sé de cómo cambia). Ayúdame a escribirla como modelo de espacio de estados: qué es el estado, las matrices G, F, W y V, qué previa poner al estado inicial y cuáles varianzas convendría estimar. Dime también cómo comprobaría con los errores de predicción si el modelo está bien.
```

### Prompt para la IA: Revisa mi deducción del filtro de Kalman

```
Te voy a pasar mi deducción del paso de corrección del filtro de Kalman en el caso escalar, completando el cuadrado en la posterior. Revisa los pasos y señala el primer error sin darme la deducción completa. Después, pídeme que la generalice al caso matricial con la condicional de la normal multivariante.
```

## La idea clave

Un modelo de espacio de estados separa lo que se quiere saber, un estado que se mueve, de lo que se observa, una medida con ruido. El filtro de Kalman aplica la regla de Bayes una vez por cada dato: predice con la ecuación de estado, y esa predicción es la previa; corrige con la medida, y la posterior es el promedio de las dos ponderado por sus precisiones. La ganancia dice cuánto pesa la medida nueva y, en el nivel local, se estabiliza en un valor que solo depende de $q/r$: 0,2584 para la celda. De paso, el filtro calcula la verosimilitud como suma de errores de predicción, con la que se estiman las varianzas o, con previas, los parámetros de un modelo macroeconómico entero; y el suavizado de Rauch-Tung-Striebel vuelve hacia atrás para usar también el futuro. **Filtrar es aplicar Bayes en cada paso: la predicción es la previa y la observación la corrige.**

## Pruébate

### Pruébate

- **¿Qué es la previa del día $t$ en el filtro de Kalman?**
  Respuesta: La predicción $N(a_t,R_t)$ que sale de empujar la posterior del día anterior con la ecuación de estado.
- **¿Entre qué valores está la ganancia del nivel local y qué significa cada extremo?**
  Respuesta: Entre 0 y 1: con 1 el filtro copia la medida y con 0 la ignora.
- **¿De qué depende la ganancia estacionaria del nivel local?**
  Respuesta: Solo del cociente $q/r$.
- **¿Qué hace el filtro un día sin medida?**
  Respuesta: Solo predice: la media no cambia y la varianza crece en $q$.
- **¿Por qué la log-verosimilitud se puede escribir como suma de errores de predicción?**
  Respuesta: Por la regla de la cadena: la conjunta es el producto de las predictivas de cada dato dado el pasado, y cada una es la normal $N(f_t,Q_t)$ que calcula el filtro.
- **¿Por qué el suavizado es más preciso que el filtrado en el medio de la serie y no en el último día?**
  Respuesta: Porque usa también los datos posteriores, y en el último día no hay datos posteriores.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es el filtro de Kalman *unscented* y en qué se diferencia del extendido para modelos no lineales?
   Pista: busca «unscented Kalman filter sigma points Julier Uhlmann».
2. ¿Qué es un filtro de partículas y cuándo conviene en lugar del de Kalman?
   Pista: busca «particle filter sequential Monte Carlo state space».
3. ¿Qué es la inicialización difusa exacta de Durbin y Koopman y por qué statsmodels descarta el primer término de la verosimilitud con la aproximada?
   Pista: busca «exact diffuse initialization Kalman filter Durbin Koopman».
4. ¿Qué es la crítica de Lucas y por qué motivó los modelos de equilibrio general con parámetros estructurales?
   Pista: busca «Lucas critique econometric policy evaluation».
5. ¿Qué es la ecuación algebraica de Riccati discreta y cómo se resuelve cuando el estado tiene varias dimensiones?
   Pista: busca «discrete algebraic Riccati equation Kalman steady state».

## Para saber más

### Para saber más

- [Kalman filter](https://en.wikipedia.org/wiki/Kalman_filter) · el filtro, sus variantes y su historia, en inglés
- [Bayesian Filtering and Smoothing (Särkkä)](https://users.aalto.fi/~ssarkka/pub/cup_book_online_20131111.pdf) · libro con el filtro y el suavizado como Bayes recursivo, versión en línea del autor, en inglés
- [UnobservedComponents en statsmodels](https://www.statsmodels.org/stable/generated/statsmodels.tsa.statespace.structural.UnobservedComponents.html) · el nivel local y otros modelos estructurales en Python, en inglés
- [Dynare](https://www.dynare.org/) · el programa para resolver y estimar modelos DSGE, en inglés
- [Vector autoregression](https://en.wikipedia.org/wiki/Vector_autoregression) · el VAR y su versión bayesiana, en inglés
- [Dynamic stochastic general equilibrium](https://en.wikipedia.org/wiki/Dynamic_stochastic_general_equilibrium) · los modelos de equilibrio general, en inglés
