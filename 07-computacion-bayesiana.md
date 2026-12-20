---
titulo: "Computación bayesiana: Monte Carlo, muestreo de importancia y MCMC en la práctica"
curso: "Estadística bayesiana"
posicion: "Capítulo 07 de 13"
url: https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
---

# Computación bayesiana: Monte Carlo, muestreo de importancia y MCMC en la práctica

*La posterior de los seis lotes tiene fórmula, Beta(15, 385), y por eso sirve de banco de pruebas: cualquier método que la calcule de otra manera tiene que dar media 0,0375 y P(p > 0,03 | y) = 0,7775. Este capítulo la recalcula sin la fórmula: con muestras directas, con pesos de importancia, con cadenas de Metropolis y de Gibbs, con el Monte Carlo hamiltoniano que usan Stan y PyMC y con una aproximación variacional. Y aprende a desconfiar: una muestra de importancia que se ve bien y no lo está, cuatro cadenas que no se juntan, un R-hat de 1,69 y una normal que se queda corta en las colas.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html.

El material de Matemática está en proceso de curado: puede tener errores.

Hasta aquí, cada posterior tuvo nombre: la beta, la gamma o la $t$ del [cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html). Sin conjugación, queda previa por verosimilitud dividida por una integral que no se sabe hacer. Este capítulo trata de cómo vivir sin esa integral. Los algoritmos de cadenas de Markov, Metropolis-Hastings y el muestreador de Gibbs, se construyen y se demuestran en [Simulación](https://aaramirez.github.io/mate-simulacion/temario.html) (caps. 10 y 11 de su temario); aquí se aplican a posteriores y, sobre todo, se diagnostican.

## La integral que no se puede hacer: la constante de normalización

> **Imagínalo así.** Para saber qué piensa un país no se entrevista a todos: se entrevista a mil escogidos al azar y se cuentan las respuestas, sabiendo cuánto puede equivocarse la cuenta. Con la posterior pasa lo mismo: si no se puede integrar, se le sacan muestras y toda pregunta se contesta contando.

**Observación 7.1** (La fábrica). Celdas Ejemplo, la fábrica ficticia de celdas de ion de litio del curso, sigue probando sus celdas lote a lote; los datos son ficticios y salen de `celdas.py` con semilla 2026 ([cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html)). Los **seis lotes** (12 defectuosas en 300) con la previa Beta(3, 97), de posterior exacta Beta(15, 385), son el banco de pruebas. Se usan además la **autonomía** de 20 baterías para el muestreador de Gibbs y dos plantas de la red, la 3 (0 de 3) y la 6 (0 de 8), para la inferencia variacional.

La posterior es

$$
\pi(\theta\mid y)=\frac{p(y\mid\theta)\,\pi(\theta)}{m(y)},\qquad m(y)=\int p(y\mid\theta)\,\pi(\theta)\,d\theta,\tag{7.1}
$$

y lo que se le pregunta también es una integral.

**Definición 7.2** (posterior no normalizada y esperanza posterior). La **posterior no normalizada** es $\tilde\pi(\theta)=p(y\mid\theta)\,\pi(\theta)$, que se evalúa en cualquier $\theta$ sin conocer $m(y)$. Para una función $h$, la **esperanza posterior** es

$$
E[h(\theta)\mid y]=\frac{\int h(\theta)\,\tilde\pi(\theta)\,d\theta}{\int\tilde\pi(\theta)\,d\theta}.\tag{7.2}
$$

Con $h(\theta)=\theta$ es la media; con $h=\mathbf 1\{\theta\in C\}$, la probabilidad de $C$; con $h(\theta)=p(\tilde y\mid\theta)$, la predictiva posterior.

Con los lotes la integral sale cerrada: $m(y)=\prod_j\binom{50}{y_j}\,B(15,385)/B(3,97)$, y su logaritmo es $-9{,}5031$. Pero basta cambiar la previa por una normal sobre el logit de $p$, o pasar a las veinte plantas del [cap. 11](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html), con veintidós parámetros, para que no haya fórmula.

La primera salida es una **malla**: evaluar $\tilde\pi$ en puntos equiespaciados y aproximar las integrales de [(7.2)](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#eq:bay07-esperanza) por sumas, como en el [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html). Pero con 100 puntos por eje, diez parámetros piden $10^{20}$ evaluaciones. Por eso la computación bayesiana moderna es computación con muestras.

*Diagrama: **Tres maneras de conocer la posterior.** A la izquierda, la fórmula: la conjugada da Beta(15, 385) sin error, pero solo existe con conjugación. En el centro, la malla: previa por verosimilitud en cada punto, dividida por la suma; sirve en una o dos dimensiones. A la derecha, las muestras: mil valores de $p$ cuyo histograma sigue a la curva exacta, con un error que no depende de cuántos parámetros tenga el modelo.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#07-diagrama-1))

## Monte Carlo directo y su error

Si se pueden sacar valores $\theta^{(1)},\dots,\theta^{(S)}$ independientes de la posterior, cualquier esperanza se estima con un promedio.

**Definición 7.3** (estimador de Monte Carlo). El **estimador de Monte Carlo** (*Monte Carlo estimator*) de $\mu_h=E[h(\theta)\mid y]$ es

$$
\hat\mu_S=\frac1S\sum_{s=1}^Sh(\theta^{(s)}),\qquad \theta^{(s)}\overset{\text{iid}}{\sim}\pi(\theta\mid y).\tag{7.3}
$$

**Teorema 7.4** (el error de Monte Carlo). Si $\sigma_h^2=\operatorname{Var}[h(\theta)\mid y]<\infty$, entonces $E(\hat\mu_S)=\mu_h$, $\operatorname{Var}(\hat\mu_S)=\sigma_h^2/S$, $\hat\mu_S\to\mu_h$ casi seguramente y $\sqrt S(\hat\mu_S-\mu_h)\to N(0,\sigma_h^2)$ en distribución. El **error estándar de Monte Carlo** (*Monte Carlo standard error*, MCSE) es $\sigma_h/\sqrt S$, y se estima con la desviación de la muestra.

**Demostración · [Teorema 7.4](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#bay07-error-mc).** Las $h(\theta^{(s)})$ son independientes, cada una con media $\mu_h$ y varianza $\sigma_h^2$. La esperanza de su promedio es $\frac1S\sum_s\mu_h=\mu_h$. Por independencia, la varianza de la suma es la suma de las varianzas: $\operatorname{Var}(\sum_sh(\theta^{(s)}))=S\sigma_h^2$, y al dividir la suma por $S$ la varianza se divide por $S^2$: queda $\sigma_h^2/S$. La convergencia casi segura es la ley fuerte de los grandes números ([Probabilidades avanzadas, cap. 7](https://aaramirez.github.io/mate-probabilidades-avanzadas/07-leyes-de-los-grandes-numeros.html)) y la normal límite, el teorema central del límite ([cap. 8](https://aaramirez.github.io/mate-probabilidades-avanzadas/08-teorema-central-del-limite.html)), los dos para variables iid con varianza finita. $\blacksquare$

∎

La mala noticia: cada cifra decimal más cuesta cien veces más muestras. La buena: $\sigma_h/\sqrt S$ no menciona la dimensión de $\theta$.

**Ejemplo 7.5** (la posterior de los lotes, contada). Con `rng = np.random.default_rng(2026)` y `rng.beta(15, 385, S)`:

| $S$ | media | MCSE | $P(p>0{,}03\mid y)$ | MCSE |
|---|---|---|---|---|
| 100 | 0,03620 | 0,00090 | 0,7400 | 0,0439 |
| 1000 | 0,03718 | 0,00029 | 0,7610 | 0,0135 |
| 10 000 | 0,03742 | 0,00009 | 0,7762 | 0,0042 |
| exacto | 0,03750 |  | 0,7775 |  |

Para estimar la probabilidad con error estándar 0,001 hacen falta $S=0{,}7775\cdot0{,}2225/0{,}001^2\approx172\,994$ muestras.

Sacar muestras independientes es fácil con la transformada inversa o el rechazo de [Simulación](https://aaramirez.github.io/mate-simulacion/temario.html). En dimensión alta no, y hacen falta las dos ideas que siguen: pesar las muestras o encadenarlas.

> **Laboratorio interactivo: Monte Carlo directo: aumenta el número de muestras con varias semillas y mira el error de la estimación caer como 1/√n**
>
> El laboratorio saca hasta 10 000 valores de Beta(15, 385) con 20 semillas a la vez. Elige qué se estima (la media, $P(p>0{,}03\mid y)$ o el cuantil 0,975) y mueve $S$. La gráfica de arriba, en escala logarítmica, pone el error de cada semilla en cada $S$, su raíz cuadrática media y la recta $\sigma/\sqrt S$, de pendiente $-1/2$; la de abajo, el histograma de la primera semilla sobre la curva exacta. La lectura compara el error medido con el teórico. ¿Cuál de las tres cantidades es la más cara de estimar, y por qué la del cuantil depende de la altura de la densidad?
>
> Cada semilla saca hasta 10 000 valores de Beta(15, 385) como cociente de gammas. Para el cuantil, el σ teórico es √(0,975 · 0,025) / π(ξ | y), con ξ el cuantil exacto.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#07-lab-4

## Muestreo de importancia: elegir la propuesta y vigilar los pesos

> **Imagínalo así.** Una encuestadora con oficina en la capital entrevista de más a los capitalinos, y después **pesa** cada respuesta: la de un capitalino cuenta menos, la del campo cuenta más. Funciona mientras haya algo de campo en la muestra; si nunca salió de la capital, ningún peso arregla lo que no se preguntó.

**Definición 7.6** (muestreo de importancia). Sea $q$ una densidad de la que se sabe sacar muestras, la **propuesta** (*proposal*), con $q(\theta)>0$ donde $\tilde\pi(\theta)>0$. El **muestreo de importancia** (*importance sampling*, IS) saca $\theta^{(s)}\sim q$ iid, les da **pesos** $w_s=\tilde\pi(\theta^{(s)})/q(\theta^{(s)})$ y estima

$$
\hat\mu_{\text{IS}}=\frac{\sum_sw_s\,h(\theta^{(s)})}{\sum_sw_s}.\tag{7.4}
$$

Como $m(y)$ aparece arriba y abajo, se cancela: [(7.4)](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#eq:bay07-is) es **autonormalizado**.

**Proposición 7.7** (por qué funciona el muestreo de importancia). (a) Si se conoce la posterior normalizada y $w=\pi(\theta\mid y)/q(\theta)$, el estimador $\frac1S\sum_sw_sh(\theta^{(s)})$ es insesgado para $\mu_h$, y $E_q(w)=1$. (b) Con $w=\tilde\pi/q$, $\frac1S\sum_sw_s$ es insesgado para $m(y)$, y el estimador autonormalizado [(7.4)](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#eq:bay07-is) converge casi seguramente a $\mu_h$.

**Demostración · [Proposición 7.7](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#bay07-is-insesgado).** (a) Cada sumando tiene esperanza $E_q[wh]=\int\frac{\pi(\theta\mid y)}{q(\theta)}h(\theta)\,q(\theta)\,d\theta=\int h(\theta)\pi(\theta\mid y)\,d\theta=\mu_h$; la hipótesis $q>0$ donde $\tilde\pi>0$ garantiza que no se pierde ningún pedazo de la integral. Con $h\equiv1$, $E_q(w)=1$. (b) Igual, $E_q[\tilde\pi/q]=\int\tilde\pi=m(y)$. El numerador de [(7.4)](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#eq:bay07-is) dividido por $S$ converge casi seguramente a $\int h\tilde\pi=m(y)\mu_h$ y el denominador dividido por $S$, a $m(y)$, por la ley fuerte; el cociente converge a $\mu_h$. El cociente de dos estimadores insesgados no es insesgado: el autonormalizado tiene un sesgo de orden $1/S$. $\blacksquare$

∎

**Proposición 7.8** (tamaño efectivo de muestra del muestreo de importancia). Con pesos normalizados $w=\pi(\theta\mid y)/q(\theta)$, si $w$ y $(h-\mu_h)^2$ no están correlacionadas bajo la posterior, a primer orden

$$
\operatorname{Var}(\hat\mu_{\text{IS}})\approx\frac{\sigma_h^2}{S/E_q(w^2)},\qquad\text{es decir,}\qquad \text{ESS}=\frac{S}{E_q(w^2)}=\frac{S}{1+\operatorname{Var}_q(w)}\le S,\tag{7.5}
$$

el **tamaño efectivo de muestra** (*effective sample size*, ESS), que se estima con los pesos de la muestra como $\widehat{\text{ESS}}=(\sum_sw_s)^2/\sum_sw_s^2$, que tampoco depende de $m(y)$.

**Demostración · [Proposición 7.8](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#bay07-ess-is).** Escribe $\bar w=\frac1S\sum w_s$ y $\hat\mu_{\text{IS}}-\mu_h=\frac{\frac1S\sum_sw_s(h_s-\mu_h)}{\bar w}$, con $h_s=h(\theta^{(s)})$. El numerador tiene media $E_q[w(h-\mu_h)]=\int(h-\mu_h)\pi(\theta\mid y)\,d\theta=0$, y $\bar w\to E_q(w)=1$. A primer orden (el método delta), $\hat\mu_{\text{IS}}-\mu_h\approx\frac1S\sum_sw_s(h_s-\mu_h)$, un promedio de $S$ términos iid de media cero, de varianza $\frac1SE_q[w^2(h-\mu_h)^2]$. Como $q\,w=\pi(\cdot\mid y)$, esa esperanza es $E_\pi[w\,(h-\mu_h)^2]$, y sin correlación entre $w$ y $(h-\mu_h)^2$ bajo la posterior vale $E_\pi(w)\,\sigma_h^2$, con $E_\pi(w)=\int\frac{\pi^2}q=E_q(w^2)$. Queda $\sigma_h^2E_q(w^2)/S$, la varianza de un promedio de $S/E_q(w^2)$ muestras directas (Kong, 1992). Como $E_q(w)=1$, $E_q(w^2)=1+\operatorname{Var}_q(w)\ge1$. Para el estimador, $E_q(w^2)/E_q(w)^2$ se aproxima por $\frac1S\sum w_s^2/\bar w^2$, y $S$ dividido por eso es $(\sum w_s)^2/\sum w_s^2$; una constante que multiplique a todos los pesos se cancela. $\blacksquare$

∎

La trampa: $\widehat{\text{ESS}}$ usa los pesos que salieron, y los que rompen el estimador son los que casi nunca salen.

**Ejemplo 7.9** (cinco propuestas para la posterior de los lotes). Con 10 000 muestras y semilla 2026, el ESS de la muestra contra el teórico $S/E_q(w^2)$, calculado en una malla fina:

| propuesta $q$ | ESS en la muestra | ESS teórico | media pesada |
|---|---|---|---|
| la previa Beta(3, 97) | 53,7 % | 53,7 % | 0,03747 |
| $N(0{,}0375;\,0{,}02^2)$ | 61,1 % | 61,8 % | 0,03775 |
| $t_3(0{,}0375;\,0{,}0095)$ | 90,1 % | 89,9 % | 0,03748 |
| $N(0{,}0375;\,0{,}0095^2)$ | 96,4 % | ≈ 0 | 0,03745 |
| $N(0{,}0375;\,0{,}005^2)$ | 20,1 % | ≈ 0 | 0,03669 |

Con la previa como propuesta, cada muestra pesa su verosimilitud, $\tilde\pi/\pi=p(y\mid\theta)$. La normal con la desviación de la posterior parece casi perfecta, 96 %, y está rota: la cola derecha de la beta es mucho más gruesa que la de una normal, $\pi^2/q$ crece sin freno y $\log E_q(w^2)$ ronda 2500. Otra corrida puede traer una muestra de la cola que se lleve todo el peso. La $t_3$ con la misma escala cubre las colas y gana.

Regla práctica: **la propuesta debe tener colas más gruesas que la posterior**. Para vigilarlo, Vehtari y coautores ajustan una Pareto a los pesos más grandes; si su índice $\hat k$ pasa de 0,7, el estimador no es confiable. Ese **muestreo de importancia suavizado con Pareto** (*Pareto smoothed importance sampling*, PSIS) es el de la validación cruzada que deja uno fuera (*leave-one-out*, LOO) del [cap. 6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html).

*Diagrama: **Dos propuestas, dos destinos.** Arriba, la posterior Beta(15, 385) y la propuesta; abajo, el logaritmo del peso. A la izquierda, la previa Beta(3, 97), más ancha que la posterior: el log-peso es la log-verosimilitud, acotado, y el ESS de la muestra coincide con el teórico. A la derecha, una normal angosta: el log-peso crece como una parábola en las dos colas y el ESS teórico es prácticamente cero, aunque la muestra diga 20 %.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#07-diagrama-2))

> **Laboratorio interactivo: Muestreo de importancia: mueve la propuesta sobre la posterior y mira cómo el tamaño efectivo de muestra cae cuando las colas no la cubren**
>
> El laboratorio saca 5000 muestras de la propuesta y dibuja la posterior Beta(15, 385), la propuesta, el histograma pesado y, abajo, el peso de cada muestra. Elige la familia (normal, $t$ con 3 grados de libertad o la previa de la fábrica) y mueve su centro y su escala. La lectura da el ESS de la muestra, el teórico y la media pesada contra la exacta 0,0375. Pon la normal con escala 0,0095 y después la $t$ con la misma escala: ¿por qué el ESS de la muestra casi no cambia y el teórico pasa de cero a 90 %? Busca con «Otra semilla» una corrida en que la normal angosta reciba una muestra de la cola.
>
> Cada muestra de q pesa w = π(p | y) / q(p). Con 5000 muestras, ESS = (Σw)² / Σw². El ESS teórico es 1 / E_q[(π/q)²], calculado en una malla fina: dice cuánto valdría la muestra si se repitiera muchas veces.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#07-lab-1

## MCMC aplicado a la posterior (Metropolis-Hastings y Gibbs se construyen en Simulación)

Cuando ninguna propuesta fija cubre la posterior, cada muestra se propone cerca de la anterior: es una **cadena de Markov Monte Carlo** (*Markov chain Monte Carlo*, MCMC), cuya distribución estacionaria es la posterior. Su construcción y su teorema de convergencia están en [Simulación](https://aaramirez.github.io/mate-simulacion/temario.html), y las cadenas de Markov, en [Procesos estocásticos](https://aaramirez.github.io/mate-procesos-estocasticos/temario.html).

**Observación 7.10** (lo que se usa de Simulación). Si la cadena es irreducible, aperiódica y tiene a $\pi(\theta\mid y)$ como estacionaria, $\frac1S\sum_sh(\theta^{(s)})\to E[h(\theta)\mid y]$ casi seguramente desde cualquier punto de partida (teorema ergódico). Metropolis-Hastings acepta la propuesta $\theta'$ con probabilidad $\min\{1,\tilde\pi(\theta')q(\theta\mid\theta')/[\tilde\pi(\theta)q(\theta'\mid\theta)]\}$, donde $m(y)$ se cancela; con una propuesta simétrica, el cociente de las $q$ vale 1 y queda el **Metropolis de paseo aleatorio** (*random-walk Metropolis*).

Una propuesta normal en $p$ cae a veces bajo cero; por eso se usa $\eta=\operatorname{logit}p=\log\frac p{1-p}$, que vive en toda la recta.

**Proposición 7.11** (la posterior en la escala logit). Si $p\mid y\sim\text{Beta}(a,b)$, la densidad de $\eta=\operatorname{logit}p$ es proporcional a $e^{a\eta}/(1+e^\eta)^{a+b}$, y su logaritmo es

$$
\ell(\eta)=a\eta-(a+b)\log(1+e^\eta)+\text{constante}.\tag{7.6}
$$

Con los lotes, $\ell(\eta)=15\eta-400\log(1+e^\eta)$.

**Demostración · [Proposición 7.11](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#bay07-jacobiano).** La inversa es $p=e^\eta/(1+e^\eta)$, con $dp/d\eta=p(1-p)$. Por el cambio de variable, la densidad de $\eta$ es $\pi(p\mid y)\,p(1-p)\propto p^{a-1}(1-p)^{b-1}p(1-p)=p^a(1-p)^b$. Con $p=e^\eta/(1+e^\eta)$ y $1-p=1/(1+e^\eta)$, eso es $e^{a\eta}(1+e^\eta)^{-a}(1+e^\eta)^{-b}$. El factor $p(1-p)$ es el **jacobiano**: olvidarlo es el error más común al reparametrizar, y la cadena muestrea entonces Beta(14, 384) en lugar de Beta(15, 385). $\blacksquare$

∎

**Ejemplo 7.12** (Metropolis en los lotes: el tamaño del paso). Desde $p=0{,}03$, con 5000 iteraciones y semilla 2026, el Metropolis de paseo aleatorio en $\eta$ con propuesta $\eta'=\eta+\text{paso}\cdot Z$ da ($\rho_1$ es la autocorrelación de un paso):

| paso | aceptación | media de $p$ | $\rho_1$ | ESS |
|---|---|---|---|---|
| 0,05 | 94,4 % | 0,03627 | 0,977 | 75 |
| 0,3 | 66,5 % | 0,03748 | 0,712 | 783 |
| 1 | 30,6 % | 0,03722 | 0,658 | 859 |
| 3 | 10,3 % | 0,03829 | 0,863 | 376 |

Con paso corto la cadena avanza a pasitos; con paso largo casi todo se rechaza. El mejor está en el medio. Para propuestas normales en dimensión alta, la aceptación óptima es 0,234 (Roberts, Gelman y Gilks, 1997); en una dimensión, cerca de 0,44.

*Diagrama: **Metropolis aplicado a la posterior de los lotes.** El estado es $\eta=\operatorname{logit}p$; se propone $\eta'$ con un paso normal; se compara $\ell(\eta')$ con $\ell(\eta)$, que ya incluye el jacobiano y donde $m(y)$ se canceló; se acepta con un sorteo o se repite el estado, y se guarda $p$. Al costado, la tabla de pasos: ni muy corto ni muy largo.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#07-diagrama-3))

El **muestreador de Gibbs** (*Gibbs sampler*) sortea cada parámetro de su condicional dado el resto, y siempre acepta. Sirve cuando las condicionales tienen nombre, como en la autonomía de las baterías con previas **independientes** para la media y la varianza: a diferencia de la normal-gamma inversa del [cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html), la conjunta ya no tiene nombre, pero sus condicionales sí.

**Proposición 7.13** (las condicionales completas de la autonomía). Con $y_i\mid\mu,\sigma^2\sim N(\mu,\sigma^2)$ independientes, $i=1,\dots,n$, y previas independientes $\mu\sim N(\mu_0,\tau_0^2)$ y $\sigma^2\sim\text{GI}(\alpha_0,\beta_0)$ (*inverse gamma*, gamma inversa, GI),

$$
\mu\mid\sigma^2,y\sim N\!\left(\frac{\mu_0/\tau_0^2+n\bar y/\sigma^2}{1/\tau_0^2+n/\sigma^2},\ \frac1{1/\tau_0^2+n/\sigma^2}\right),\qquad
\sigma^2\mid\mu,y\sim\text{GI}\!\left(\alpha_0+\frac n2,\ \beta_0+\frac12\sum_i(y_i-\mu)^2\right).\tag{7.7}
$$

**Demostración · [Proposición 7.13](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#bay07-gibbs).** La posterior conjunta es proporcional a

$$
\exp\!\Big\{-\frac{(\mu-\mu_0)^2}{2\tau_0^2}\Big\}\,(\sigma^2)^{-\alpha_0-1}e^{-\beta_0/\sigma^2}\,(\sigma^2)^{-n/2}\exp\!\Big\{-\frac{\sum_i(y_i-\mu)^2}{2\sigma^2}\Big\}.
$$

Como función de $\mu$ con $\sigma^2$ fijo, sobreviven el primer y el último factor. Con $\sum_i(y_i-\mu)^2=\sum_i(y_i-\bar y)^2+n(\mu-\bar y)^2$, el exponente es, salvo constantes, $-\frac12[\mu^2(1/\tau_0^2+n/\sigma^2)-2\mu(\mu_0/\tau_0^2+n\bar y/\sigma^2)]$, y completar el cuadrado da la normal de [(7.7)](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#eq:bay07-gibbs): precisión la suma de precisiones, media el promedio de $\mu_0$ y $\bar y$ ponderado por ellas. Como función de $\sigma^2$ con $\mu$ fijo, sobreviven $(\sigma^2)^{-(\alpha_0+n/2)-1}\exp\{-[\beta_0+\frac12\sum(y_i-\mu)^2]/\sigma^2\}$, que es el núcleo de la gamma inversa del enunciado. $\blacksquare$

∎

**Ejemplo 7.14** (Gibbs con la autonomía de las baterías). Las 20 baterías tienen $\bar y=11{,}645$ horas. Con $\mu\sim N(12;\,0{,}3^2)$ y $\sigma^2\sim\text{GI}(2;\,0{,}81)$, las del cap. 2 pero independientes, el Gibbs parte de $(\mu,\sigma^2)=(12,1)$ con semilla 2026. En un ciclo ya está en la zona alta. Con 5000 ciclos, descartando los primeros 500, $E(\mu\mid y)=11{,}7211$, intervalo del 95 % $(11{,}4449;\ 11{,}9940)$, $E(\sigma^2\mid y)=0{,}5264$, y la autocorrelación de un paso en $\mu$ es 0,021: casi muestras independientes. La media queda entre el 11,7552 del modelo con $\sigma=0{,}9$ conocida y el 11,6619 de la normal-gamma inversa del cap. 2.

*Diagrama: **El muestreador de Gibbs como escalera.** Las curvas de nivel de la posterior conjunta de $(\mu,\sigma^2)$ y los primeros catorce ciclos desde $(12,1)$: un tramo horizontal cuando se sortea $\mu$ y uno vertical cuando se sortea $\sigma^2$. Si las dos variables estuvieran muy correlacionadas, la escalera tendría peldaños diminutos; es la razón para muestrear por bloques, como hace el [cap. 9](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html) con los coeficientes de la regresión.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#07-diagrama-4))

## Diagnósticos de convergencia: trazas, R-hat y tamaño efectivo de muestra

Ninguna prueba demuestra que una cadena convergió; hay síntomas de que no lo hizo. Se corren varias cadenas desde puntos dispersos y se mira si cuentan la misma historia.

La **traza** (*trace plot*) dibuja cada cadena contra la iteración: sanas, son una banda de ruido encimada; enfermas, suben, bajan o se quedan en niveles distintos. Las primeras iteraciones se descartan: es el **calentamiento** (*warm-up*), que Stan y PyMC usan además para ajustar el paso.

**Definición 7.15** (R-hat partido). Se tienen $M$ cadenas de largo $2N$ después del calentamiento; se parte cada una en dos mitades, que dan $2M$ secuencias de largo $N$, con medias $\bar\theta_j$ y varianzas $s_j^2$. Sean $W=\frac1{2M}\sum_js_j^2$ la varianza **dentro** de las secuencias y $B=\frac N{2M-1}\sum_j(\bar\theta_j-\bar\theta)^2$ la varianza **entre** ellas. El estimador de la varianza posterior que mezcla las dos es $\widehat{\text{var}}^+=\frac{N-1}NW+\frac1NB$, y

$$
\hat R=\sqrt{\widehat{\text{var}}^+/W}.\tag{7.8}
$$

Si las cadenas exploran lo mismo, $\hat R\approx1$; si alguna no ha llegado, $B$ crece y $\hat R>1$. Partirlas detecta además tendencias. El **R-hat** (*potential scale reduction factor*) de Gelman y Rubin (1992) pedía $\hat R<1{,}1$; Vehtari, Gelman, Simpson, Carpenter y Bürkner (2021) lo calculan sobre los rangos de las muestras, para que funcione también con colas pesadas, y piden $\hat R<1{,}01$. Es el que da `az.summary`.

**Ejemplo 7.16** (cuatro cadenas en los lotes). Cuatro cadenas de Metropolis en $\eta$ salen de $p=0{,}005$, $0{,}02$, $0{,}08$ y $0{,}2$, con semillas 2026 a 2029. Con paso 0,05, el R-hat partido es 1,689 a las 200 iteraciones y 1,040 a las 2000: todavía no. Con paso 0,5, 1,036 a las 200 y 1,004 a las 2000: listo.

*Diagrama: **Trazas que no se juntan y trazas que sí.** A la izquierda, paso 0,05 y 200 iteraciones: cada cadena se arrastra desde su punto de partida y el R-hat es 1,69. A la derecha, paso 0,5 y 2000 iteraciones: en pocas decenas de pasos las cuatro forman una sola banda alrededor de 0,0375 y el R-hat es 1,004.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#07-diagrama-5))

> **Laboratorio interactivo: Cuatro cadenas desde puntos distintos: mira las trazas mezclarse y el R-hat bajar hacia 1**
>
> El laboratorio corre en vivo cuatro cadenas de Metropolis sobre la posterior de los lotes, desde $p=0{,}005$, $0{,}02$, $0{,}08$ y $0{,}2$. Mueve el tamaño del paso y el número de iteraciones. Arriba se dibujan las trazas; abajo, el R-hat partido calculado con la segunda mitad de lo que va corrido, con la línea de 1,01. La lectura da la aceptación, la media contra la exacta 0,0375 y, al terminar, el ESS. Encuentra el paso más corto con el que el R-hat baja de 1,01 en 2000 iteraciones, y un paso tan largo que vuelva a subir.
>
> Cada cadena es Metropolis en η = logit p con la posterior Beta(15, 385). El R-hat descarta la primera mitad (el calentamiento), parte cada cadena en dos y compara la varianza entre las ocho mitades con la de dentro.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#07-lab-2

**Definición 7.17** (tamaño efectivo de muestra de una cadena). Si la cadena estacionaria tiene autocorrelaciones $\rho_k=\operatorname{Corr}(\theta^{(s)},\theta^{(s+k)})$, el **tamaño efectivo de muestra** (*effective sample size*, ESS) es

$$
\text{ESS}=\frac S{1+2\sum_{k=1}^\infty\rho_k},\tag{7.9}
$$

el número de muestras independientes que darían la misma varianza del promedio, y el error estándar de Monte Carlo de la media es $\sigma/\sqrt{\text{ESS}}$.

**Proposición 7.18** (el ESS de una cadena autorregresiva). Si $\theta^{(s)}$ es estacionaria con varianza $\sigma^2$ y $\rho_k=\rho^k$, con $|\rho|<1$ (el caso AR(1)), entonces $S\operatorname{Var}(\bar\theta_S)\to\sigma^2\frac{1+\rho}{1-\rho}$ y $\text{ESS}=S\,\frac{1-\rho}{1+\rho}$.

**Demostración · [Proposición 7.18](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#bay07-ar1).** $\operatorname{Var}(\sum_s\theta^{(s)})=\sum_s\sum_t\operatorname{Cov}(\theta^{(s)},\theta^{(t)})=\sigma^2\big[S+2\sum_{k=1}^{S-1}(S-k)\rho^k\big]$, porque hay $S-k$ pares a distancia $k$. Al dividir por $S^2$ y multiplicar por $S$: $S\operatorname{Var}(\bar\theta_S)=\sigma^2\big[1+2\sum_{k=1}^{S-1}(1-k/S)\rho^k\big]$. Cada término tiende a $\rho^k$ y está acotado por $|\rho|^k$, sumable, así que la suma tiende a $\sum_{k\ge1}\rho^k=\rho/(1-\rho)$ y el corchete a $1+2\rho/(1-\rho)=(1+\rho)/(1-\rho)$. Igualar $\sigma^2(1+\rho)/[S(1-\rho)]$ con $\sigma^2/\text{ESS}$ da el ESS del enunciado, que es [(7.9)](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#eq:bay07-ess) con $\sum_k\rho^k=\rho/(1-\rho)$. $\blacksquare$

∎

Con $\rho=0{,}9$, mil iteraciones valen 52,6 independientes; con $\rho=0{,}99$, cinco. La suma de [(7.9)](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#eq:bay07-ess) se corta donde las autocorrelaciones se vuelven ruido (Geyer, 1992). Vehtari y coautores separan el **ESS de bulto** (*bulk*), para medias y medianas, del **ESS de cola** (*tail*), para los cuantiles 5 % y 95 %, y piden al menos 400 de cada uno con cuatro cadenas.

*Diagrama: **La autocorrelación decide cuánto vale la cadena.** Las autocorrelaciones de dos cadenas de 5000 iteraciones en los lotes. Con paso 0,05 empiezan en 0,98 y siguen por encima de 0,3 a los 40 retardos: ESS 75. Con paso 1 empiezan en 0,66 y se apagan hacia el retardo 10: ESS 859.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#07-diagrama-6))

*Diagrama: **Qué hacer después de muestrear.** Cuatro preguntas en orden: ¿divergencias? (subir `target_accept` y, si siguen, reparametrizar); ¿algún R-hat mayor que 1,01? (mirar las trazas: otra moda apunta a un problema de identificación del [cap. 10](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html); si solo mezclan despacio, más iteraciones); ¿ESS de bulto o de cola menor que 400? (más muestras); ¿avisos de profundidad máxima o de energía? (reparametrizar o reescalar). Si todo pasa, la comprobación predictiva posterior del [cap. 6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html), y recién entonces se usa la posterior.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#07-diagrama-7))

## Más allá del paseo aleatorio: muestreadores de Langevin, Monte Carlo hamiltoniano y NUTS

> **Imagínalo así.** Una canica dentro de un tazón no salta al azar: rueda, gana velocidad al bajar, la pierde al subir y recorre una curva larga que sigue la forma del tazón. Si el tazón es la posterior al revés, hondo donde la probabilidad es alta, empujar la canica es una manera de llegar lejos sin salir de la zona probable.

Las propuestas que usan el **gradiente** de $\log\tilde\pi$ saben hacia dónde sube la posterior. La más simple es el **algoritmo de Langevin ajustado por Metropolis** (*Metropolis-adjusted Langevin algorithm*, MALA), de Roberts y Tweedie (1996): propone $\theta'=\theta+\frac{\varepsilon^2}2\nabla\log\tilde\pi(\theta)+\varepsilon Z$, un paso hacia arriba más ruido, y corrige con Metropolis-Hastings, porque esa propuesta no es simétrica.

**Definición 7.19** (Monte Carlo hamiltoniano). Se agrega un **momento** $r$, independiente de $\theta$, con $r\sim N(0,M)$, y se define la energía $H(\theta,r)=U(\theta)+\frac12r^\top M^{-1}r$, con $U=-\log\tilde\pi$ la energía potencial. La densidad conjunta es $\propto e^{-H}$, cuya marginal en $\theta$ es la posterior. Cada iteración del **Monte Carlo hamiltoniano** (*Hamiltonian Monte Carlo*, HMC) sortea un momento nuevo, recorre $L$ pasos del **salto de rana** (*leapfrog*) de tamaño $\varepsilon$,

$$
r\leftarrow r-\tfrac\varepsilon2\nabla U(\theta),\qquad \theta\leftarrow\theta+\varepsilon M^{-1}r,\qquad r\leftarrow r-\tfrac\varepsilon2\nabla U(\theta),\tag{7.10}
$$

y acepta el punto final $(\theta^*,r^*)$ con probabilidad $\min\{1,\exp[H(\theta,r)-H(\theta^*,r^*)]\}$.

El salto de rana integra las ecuaciones de Hamilton con error; la aceptación lo corrige.

**Proposición 7.20** (el salto de rana conserva el volumen y es reversible). Cada paso [(7.10)](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#eq:bay07-leapfrog) es una transformación de $(\theta,r)$ con jacobiano de determinante 1, y si se aplica a $(\theta^*,-r^*)$ devuelve $(\theta,-r)$. Por eso la regla de aceptación de la definición deja invariante la densidad $\propto e^{-H}$.

**Demostración · [Proposición 7.20](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#bay07-leapfrog).** **Volumen.** El paso se compone de tres cortes. El primero, $(\theta,r)\mapsto(\theta,r-\frac\varepsilon2\nabla U(\theta))$, tiene jacobiano $\begin{pmatrix}I&0\\-\frac\varepsilon2\nabla^2U&I\end{pmatrix}$, triangular con unos en la diagonal: determinante 1. El segundo, $(\theta,r)\mapsto(\theta+\varepsilon M^{-1}r,r)$, tiene $\begin{pmatrix}I&\varepsilon M^{-1}\\0&I\end{pmatrix}$: determinante 1. El tercero es como el primero. El determinante de la composición es el producto, 1, y lo mismo para $L$ pasos.

**Reversibilidad.** Sea $(\theta_1,r_1)$ el resultado de un paso desde $(\theta_0,r_0)$, con $r_{1/2}=r_0-\frac\varepsilon2\nabla U(\theta_0)$, $\theta_1=\theta_0+\varepsilon M^{-1}r_{1/2}$ y $r_1=r_{1/2}-\frac\varepsilon2\nabla U(\theta_1)$. Desde $(\theta_1,-r_1)$: el primer corte da $-r_1-\frac\varepsilon2\nabla U(\theta_1)=-r_{1/2}$; el segundo, $\theta_1-\varepsilon M^{-1}r_{1/2}=\theta_0$; el tercero, $-r_{1/2}-\frac\varepsilon2\nabla U(\theta_0)=-r_0$. Se llega a $(\theta_0,-r_0)$, y por inducción vale para $L$ pasos.

**Invariancia.** La propuesta «$L$ saltos y cambiar el signo del momento» es entonces una involución que conserva el volumen: la densidad de proponer $(\theta^*,-r^*)$ desde $(\theta,r)$ es la misma que la de volver. En la razón de Metropolis-Hastings los términos de la propuesta se cancelan y queda $e^{-H(\theta^*,r^*)}/e^{-H(\theta,r)}$, porque $H$ es par en $r$. La propuesta con esa aceptación cumple el balance detallado respecto de $e^{-H}$, y sortear un momento nuevo de su condicional exacta también la deja invariante (Neal, 2011). $\blacksquare$

∎

La ventaja crece con la dimensión $d$. Para que la aceptación no se desplome, el paso del paseo aleatorio debe achicarse como $d^{-1/2}$, el de MALA como $d^{-1/3}$ y el del hamiltoniano como $d^{-1/4}$, con aceptaciones óptimas de 0,234, 0,574 y 0,651 (Roberts y Rosenthal, 1998; Beskos y coautores, 2013). Con mil parámetros, el paseo aleatorio necesita del orden de mil veces más iteraciones que con uno; el hamiltoniano, menos de seis veces más saltos de rana.

**Ejemplo 7.21** (la banana). La densidad de tipo Rosenbrock $\pi(x,y)\propto\exp\{-\frac12[x^2+4(y-x^2)^2]\}$ tiene forma de banana: $x\sim N(0,1)$ y, dado $x$, $y\sim N(x^2;\,0{,}5^2)$, así que $E(y)=1$. Con 2000 iteraciones desde el origen y semilla 2026, el paseo aleatorio con paso 0,5 acepta el 54,4 %, estima $E(y)\approx0{,}711$ y su ESS en $y$ es 44. El hamiltoniano con $\varepsilon=0{,}1$ y $L=15$ acepta el 98,4 %, estima 0,975 y su ESS es 320. Pero gastó 30 000 gradientes contra 2000 evaluaciones, y en dos dimensiones, por evaluación, el paseo no pierde: la diferencia aparece con cientos de parámetros.

Si $\varepsilon$ es grande para la curvatura, el salto de rana se sale de la zona probable y $H$ explota: es una **divergencia** (*divergent transition*). Stan y PyMC las reportan porque señalan regiones inexploradas, como el cuello del embudo de Neal del [cap. 11](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html).

Con $L$ corto se vuelve paseo aleatorio; con $L$ largo, la trayectoria da la vuelta y regresa. El **NUTS** (*No-U-Turn Sampler*) de Hoffman y Gelman (2014) lo elige solo: duplica la trayectoria hacia adelante y hacia atrás hasta que empieza a dar la vuelta, y muestrea un punto de ella de modo que se conserve el balance. Durante el calentamiento ajusta $\varepsilon$ para que la aceptación media sea `target_accept` (0,8 por omisión) y estima la matriz de masa $M$ con las varianzas de la posterior.

*Diagrama: **Paseo aleatorio contra trayectoria hamiltoniana sobre la banana.** A la izquierda, las primeras 60 iteraciones del paseo aleatorio: pasos cortos, muchos repetidos, y la cadena atrapada en un brazo. A la derecha, las primeras 12 iteraciones del hamiltoniano, con sus trayectorias del salto de rana punteadas: curvas largas que siguen la forma de la banana y llegan lejos.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#07-diagrama-8))

> **Laboratorio interactivo: Paseo aleatorio frente a Monte Carlo hamiltoniano sobre una posterior en forma de banana**
>
> El laboratorio corre en vivo 2000 iteraciones de los dos métodos sobre la banana, con la misma semilla. Mueve el paso del paseo aleatorio, el $\varepsilon$ del salto de rana y el número de saltos $L$. Los dos paneles dibujan las muestras sobre la banana sombreada, los últimos pasos del paseo y la última trayectoria hamiltoniana; la lectura da las aceptaciones, $E(x)$, $E(y)$ y la desviación de $y$ contra los exactos 0, 1 y 1,5, el ESS y el ESS por cada mil evaluaciones. Sube $\varepsilon$ hasta que aparezcan divergencias y mira dónde se salen las trayectorias; después baja $L$ a 1 y compara el hamiltoniano con MALA.
>
> π(x, y) ∝ exp{−½[x² + 4(y − x²)²]}: x es normal estándar e y, dado x, es normal de media x² y desviación 0,5. Exactos: E(x) = 0, E(y) = 1, de(y) = 1,5. Cada iteración del hamiltoniano evalúa L gradientes; la del paseo, una densidad.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#07-lab-3

## Lenguajes de programación probabilística: Stan y PyMC

Un **lenguaje de programación probabilística** (*probabilistic programming language*, PPL) deja al usuario escribir el modelo; el sistema construye $\log\tilde\pi$, calcula sus gradientes por **diferenciación automática** (*automatic differentiation*), transforma los parámetros restringidos a toda la recta con su jacobiano, como en [Proposición 7.11](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#bay07-jacobiano), corre NUTS en varias cadenas y entrega las muestras.

**Stan** (Carpenter y coautores, 2017) tiene su propio lenguaje, que se compila a C++; se usa desde Python con `cmdstanpy`, desde R con `rstan` o `cmdstanr`, y a través de `brms` con fórmulas de R ([cap. 10](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html)). Los lotes en Stan:

```
data {
  int<lower=0> J;
  array[J] int<lower=0> n;
  array[J] int<lower=0> y;
}
parameters {
  real<lower=0, upper=1> p;
}
model {
  p ~ beta(3, 97);
  y ~ binomial(n, p);
}
```

**PyMC** (Salvatier, Wiecki y Fonnesbeck, 2016) escribe el modelo en Python sobre PyTensor; **NumPyro**, sobre JAX, de Google. Los resultados se analizan con **ArviZ**: `az.summary` da medias, intervalos, R-hat y ESS; `az.plot_trace`, las trazas; `az.loo` y `az.compare`, los criterios del [cap. 6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html).

*Diagrama: **El flujo de trabajo bayesiano en un lenguaje probabilístico.** Arriba, escribir el modelo, elegir la previa, revisarla con la predictiva previa ([cap. 3](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html)) y ajustar con NUTS. Abajo, diagnosticar, comparar los datos con réplicas de la predictiva posterior y decidir ([cap. 4](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html)). Las flechas punteadas devuelven al modelo cuando la previa predictiva es absurda o los datos no se parecen a las réplicas, y al ajuste cuando falla el diagnóstico.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#07-diagrama-9))

### Práctica (en la terminal): Los seis lotes en PyMC contra la posterior exacta

Vas a muestrear con NUTS la posterior beta-binomial de los lotes y compararla con la exacta Beta(15, 385) del [cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html). Trabaja en la carpeta `estadistica-bayesiana` del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html), con el entorno activado:

```
# Windows
cd $HOME\estadistica-bayesiana
.venv\Scripts\activate

# macOS y Linux
cd ~/estadistica-bayesiana
source .venv/bin/activate
```

1. Guarda este programa como `lotes_pymc.py` en la carpeta.

```
"""Los seis lotes en PyMC: muestrear la posterior beta-binomial y compararla con la exacta Beta(15, 385).

Uso: python lotes_pymc.py   (en la carpeta estadistica-bayesiana, junto a celdas.py)
"""
import time

import arviz as az
import matplotlib.pyplot as plt
import numpy as np
import pymc as pm
from scipy import stats
from celdas import cargar

d = cargar("lotes")
print(d)

with pm.Model() as modelo:
    p = pm.Beta("p", alpha=3, beta=97)                     # la previa de la fábrica
    pm.Binomial("y", n=d["celdas"].to_numpy(), p=p, observed=d["defectuosas"].to_numpy())
    t0 = time.perf_counter()
    idata = pm.sample(draws=1000, tune=1000, chains=4, cores=1, random_seed=2026)
    print(f"Tiempo de muestreo: {time.perf_counter() - t0:.1f} s")

resumen = az.summary(idata, var_names=["p"], ci_prob=0.95, ci_kind="eti", round_to=4)
print(resumen.T)                                            # R-hat, ESS de bulto y de cola, error de Monte Carlo

muestras = idata.posterior["p"].to_numpy().ravel()
exacta = stats.beta(15, 385)                                # la posterior del cap. 2
print(f"media  muestreada {muestras.mean():.4f}   exacta {exacta.mean():.4f}")
print(f"de     muestreada {muestras.std(ddof=1):.4f}   exacta {exacta.std():.4f}")
print("2,5 % y 97,5 %: muestreados", np.round(np.quantile(muestras, [0.025, 0.975]), 4),
      " exactos", np.round(exacta.ppf([0.025, 0.975]), 4))
print(f"P(p > 0,03): muestreada {(muestras > 0.03).mean():.4f}   exacta {exacta.sf(0.03):.4f}")

malla = np.linspace(0.005, 0.08, 400)
fig, ejes = plt.subplots(1, 2, figsize=(11, 4))
for c in range(4):
    ejes[0].plot(idata.posterior["p"].sel(chain=c), lw=0.6, label=f"cadena {c + 1}")
ejes[0].set_xlabel("iteración")
ejes[0].set_ylabel("p")
ejes[0].set_title("Trazas de las cuatro cadenas")
ejes[0].legend(fontsize=8)
ejes[1].hist(muestras, bins=50, density=True, alpha=0.5, label="muestras de PyMC")
ejes[1].plot(malla, exacta.pdf(malla), lw=2, label="exacta Beta(15, 385)")
ejes[1].set_xlabel("p")
ejes[1].legend()
ejes[1].set_title("Histograma contra la posterior exacta")
plt.tight_layout()
plt.savefig("lotes_pymc.png", dpi=120)
plt.show()
```

2. Ejecútalo:

```
python lotes_pymc.py
```

**Qué observar:** PyMC elige NUTS («NUTS: [p]») y muestrea en la escala logit sin que se lo pidas. El resumen da R-hat 1,0009, ESS de bulto 1831 y de cola 2704 de las 4000 muestras, y error de Monte Carlo de la media 0,0002. La media muestreada es 0,0372 contra 0,0375 exacta, la desviación 0,0095 en las dos, el intervalo de colas iguales $(0{,}0205;\ 0{,}0580)$ contra $(0{,}0212;\ 0{,}0582)$ y $P(p>0{,}03)$ 0,7782 contra 0,7775: las diferencias caben en dos errores de Monte Carlo. Las trazas forman una sola banda y el histograma sigue a la curva. En la máquina de prueba, con Windows, el muestreo tardó entre 2,6 y 6,4 segundos y el programa completo unos 14: anota el tiempo de la tuya.

**Observación 7.22** (PyMC sin compilador de C). En Windows sin compilador de C, PyTensor avisa «g++ not available» y calcula en Python puro, más despacio. Aquí no importa; en los modelos jerárquicos del [cap. 11](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html), usa pocas muestras (`draws=1000, tune=1000`). El resultado no cambia, solo el tiempo.

## Inferencia variacional como alternativa rápida

> **Imagínalo así.** Un sastre apurado no corta un traje a la medida: elige de la percha la talla que mejor queda, y la entrega en minutos. La inferencia variacional escoge, de una familia de distribuciones fáciles, la que más se parece a la posterior.

**Definición 7.23** (inferencia variacional). Dada una familia $\mathcal Q$ de densidades fáciles, la **inferencia variacional** (*variational inference*) busca

$$
q^*=\arg\min_{q\in\mathcal Q}\operatorname{KL}\big(q\,\|\,\pi(\cdot\mid y)\big),\qquad \operatorname{KL}(q\,\|\,\pi)=\int q(\theta)\log\frac{q(\theta)}{\pi(\theta\mid y)}\,d\theta,
$$

la divergencia de Kullback-Leibler (KL) de [Teoría de la información](https://aaramirez.github.io/teoria-de-la-informacion/03-informacion-mutua-y-divergencia.html). Si $\mathcal Q$ son las densidades que factorizan, $q(\theta)=\prod_jq_j(\theta_j)$, se llama de **campo medio** (*mean field*).

**Teorema 7.24** (la cota inferior de la evidencia). Para toda densidad $q$ con $q>0$ solo donde $\tilde\pi>0$,

$$
\log m(y)=\underbrace{E_q[\log p(y,\theta)]-E_q[\log q(\theta)]}_{\text{ELBO}(q)}+\operatorname{KL}\big(q\,\|\,\pi(\cdot\mid y)\big),\tag{7.11}
$$

con $p(y,\theta)=p(y\mid\theta)\pi(\theta)$. Minimizar la KL equivale a maximizar la **cota inferior de la evidencia** (*evidence lower bound*, ELBO), que solo usa $\tilde\pi$ y, como la KL es no negativa, nunca pasa de $\log m(y)$.

**Demostración · [Teorema 7.24](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#bay07-elbo).** Para todo $\theta$, de [(7.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#eq:bay07-posterior), $\log m(y)=\log p(y,\theta)-\log\pi(\theta\mid y)$. Suma y resta $\log q(\theta)$: $\log m(y)=[\log p(y,\theta)-\log q(\theta)]+[\log q(\theta)-\log\pi(\theta\mid y)]$. El lado izquierdo no depende de $\theta$; toma la esperanza bajo $q$ de los dos lados. El primer corchete da el ELBO y el segundo, la KL. La KL es mayor o igual que cero por la desigualdad de Jensen aplicada al logaritmo, que es cóncavo: $-\operatorname{KL}=E_q[\log(\pi/q)]\le\log E_q[\pi/q]\le\log1=0$. $\blacksquare$

∎

Esta KL castiga poner masa de $q$ donde la posterior casi no tiene, y no castiga dejar sin cubrir una zona donde sí tiene: $q^*$ tiende a ser **más angosta** que la posterior.

**Proposición 7.25** (el campo medio subestima la varianza). Si la posterior es $N(\mu,\Sigma)$ en dos dimensiones, con precisión $\Lambda=\Sigma^{-1}$ y correlación $\rho$, la aproximación de campo medio óptima es $q_j=N(\mu_j,1/\Lambda_{jj})$, y $1/\Lambda_{jj}=\sigma_j^2(1-\rho^2)$: la varianza marginal se subestima en el factor $1-\rho^2$.

**Demostración · [Proposición 7.25](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#bay07-campo-medio).** Con $q=q_1q_2$, el ELBO como función de $q_1$ con $q_2$ fija es $E_{q_1}\{E_{q_2}[\log\pi(\theta\mid y)]\}-E_{q_1}[\log q_1]+\text{constante}$, que es $-\operatorname{KL}(q_1\|g)$ más una constante, con $\log g(\theta_1)=E_{q_2}[\log\pi(\theta\mid y)]$ normalizada; se maximiza con $q_1=g$. Con $\log\pi=-\frac12(\theta-\mu)^\top\Lambda(\theta-\mu)+c$, $E_{q_2}[\log\pi]=-\frac12\Lambda_{11}(\theta_1-\mu_1)^2-\Lambda_{12}(\theta_1-\mu_1)(m_2-\mu_2)+c'$, con $m_2$ la media de $q_2$. Es cuadrático en $\theta_1$ con coeficiente $-\frac12\Lambda_{11}$: $q_1$ es normal con varianza $1/\Lambda_{11}$ y media $\mu_1-\frac{\Lambda_{12}}{\Lambda_{11}}(m_2-\mu_2)$. Lo mismo para $q_2$. El punto fijo de las dos medias es $m=\mu$. Invirtiendo la matriz de $2\times2$, $\Lambda_{11}=\sigma_2^2/\det\Sigma=\sigma_2^2/[\sigma_1^2\sigma_2^2(1-\rho^2)]=1/[\sigma_1^2(1-\rho^2)]$. $\blacksquare$

∎

Con $\rho=0{,}9$, la desviación de cada marginal sale al 43,6 % de la verdadera. La **inferencia variacional automática** (*automatic differentiation variational inference*, ADVI) de Kucukelbir y coautores (2017) generaliza el ejemplo: lleva los parámetros a toda la recta, como en [Proposición 7.11](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#bay07-jacobiano), usa normales de campo medio y maximiza el ELBO con gradientes estocásticos. En PyMC es `pm.fit(method="advi")`; en Stan, `variational` y el más reciente `pathfinder`.

**Ejemplo 7.26** (una normal en logit para tres posteriores). Para cada posterior, la normal $q=N(m,s^2)$ en $\eta=\operatorname{logit}p$ que maximiza el ELBO, calculado con cuadratura de Gauss-Hermite:

|  | lotes | planta 3 | planta 6 |
|---|---|---|---|
| posterior | Beta(15, 385) | Beta(3, 100) | Beta(1, 9) |
| $q$ en logit: media; de | −3,2772; 0,2635 | −3,6683; 0,5892 | −2,6484; 1,1198 |
| exacta en logit: media; de | −3,2776; 0,2675 | −3,6774; 0,6364 | −2,7179; 1,3276 |
| 95 % exacto en $p$ | 0,0212 a 0,0582 | 0,0061 a 0,0690 | 0,0028 a 0,3363 |
| 95 % de $q$ en $p$ | 0,0220 a 0,0595 | 0,0080 a 0,0749 | 0,0078 a 0,3885 |
| KL | 0,0049 | 0,0250 | 0,0531 |

Con 300 celdas la normal casi coincide; con pocas, la posterior en logit tiene una cola izquierda larga y $q$ la corta: desviación 1,12 contra 1,33, y el extremo inferior casi triple del verdadero.

*Diagrama: **La normal variacional y lo que no ve.** A la izquierda, la posterior de la planta 6 en la escala logit, con su cola larga hacia la izquierda, y la normal que maximiza el ELBO, más angosta. A la derecha, los intervalos del 95 % en la escala de $p$, exactos contra variacionales: con los lotes casi iguales, con la planta 6 desplazados.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#07-diagrama-10))

> **Laboratorio interactivo: Inferencia variacional: ajusta una normal a una posterior asimétrica y mira cuánto se quedan cortas sus colas frente a las muestras de MCMC**
>
> Elige una de las tres posteriores y la escala del dibujo (logit o $p$). Mueve la media y la desviación de la normal $q$ y mira el ELBO, o deja que «Maximizar el ELBO» las suba por gradiente. La gráfica pone la posterior exacta, la $q$ y el histograma de 4000 muestras de una cadena de Metropolis; la lectura compara los intervalos del 95 % exacto, variacional y de MCMC, y la masa de $q$ en cada cola. Con la planta 6, ¿qué cola se queda corta? Pasa a la escala de $p$: ¿por qué la cola derecha de $q$ ahora sobra?
>
> Planta 6: 0 de 8 con previa uniforme; planta 3: 0 de 3 con la previa Beta(3, 97); lotes: 12 de 300. q = N(m, s²) en η = logit p, como hace la inferencia variacional automática de Stan y PyMC. ELBO = E_q[log π(η | y)] + H(q); aquí la posterior está normalizada, así que ELBO = −KL(q ‖ π) y el máximo posible es 0.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#07-lab-5

La inferencia variacional sirve cuando los datos son muchos y el tiempo poco (modelos de temas, autocodificadores variacionales, redes neuronales bayesianas), pero no garantiza su error: conviene contrastarla con MCMC antes de confiar en sus colas.

> **En la práctica.** **Dónde corre la computación bayesiana.** Stan está detrás de Prophet, la biblioteca de pronósticos de Meta, y de la farmacometría de Torsten; PyMC sostiene PyMC-Marketing, con modelos de mezcla de medios para repartir presupuestos de publicidad; NumPyro corre en tarjetas gráficas. El muestreo de importancia vive en la validación LOO con PSIS de `az.loo` y en los filtros de partículas, parientes no normales del filtro de Kalman del [cap. 12](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html). Una fábrica como Celdas Ejemplo los correría cada noche: si un R-hat pasa de 1,01, el reporte no sale.

## Ejercicios

**Ejercicio 7.1** ★☆☆. Con muestras directas de Beta(15, 385), ¿cuántas hacen falta para estimar $P(p>0{,}03\mid y)=0{,}7775$ con error estándar 0,005? ¿Y para la media, 0,0375 con desviación 0,0095, con error estándar 0,0001?

**Pista.** $S=\sigma_h^2/\text{MCSE}^2$, con $\sigma_h^2=P(1-P)$ para la probabilidad.

**Solución.** Para la probabilidad, $0{,}7775\cdot0{,}2225/0{,}005^2=0{,}1730/0{,}000025=6920$. Para la media, $0{,}0095^2/0{,}0001^2=9025$.

**Ejercicio 7.2** ★☆☆. La tasa de fallas diarias de la fábrica tiene posterior Gamma(132, 62) ([cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html)). Escribe la log-densidad, salvo constantes, de $\eta=\log\lambda$, la que usaría un Metropolis en toda la recta.

**Pista.** $\lambda=e^\eta$ y $d\lambda/d\eta=e^\eta$.

**Solución.** La densidad de $\eta$ es $\lambda^{131}e^{-62\lambda}\cdot\lambda$ con $\lambda=e^\eta$: $\ell(\eta)=132\eta-62e^\eta$. Sin el jacobiano saldría $131\eta-62e^\eta$, que es la de Gamma(131, 62).

**Ejercicio 7.3** ★★☆. Demuestra que $\widehat{\text{ESS}}=(\sum_sw_s)^2/\sum_sw_s^2$ está entre 1 y $S$, que vale $S$ si y solo si todos los pesos son iguales y que vale 1 si un solo peso es distinto de cero.

**Pista.** Cauchy-Schwarz con los vectores $(w_1,\dots,w_S)$ y $(1,\dots,1)$; para la cota inferior, $(\sum w_s)^2\ge\sum w_s^2$ cuando los pesos son no negativos.

**Solución.** Por Cauchy-Schwarz, $(\sum w_s\cdot1)^2\le\sum w_s^2\cdot S$, con igualdad si y solo si $w$ es proporcional a $(1,\dots,1)$: $\widehat{\text{ESS}}\le S$. Como los pesos son no negativos, $(\sum w_s)^2=\sum w_s^2+\sum_{s\neq t}w_sw_t\ge\sum w_s^2$, así que $\widehat{\text{ESS}}\ge1$, con igualdad si y solo si todos los productos cruzados son cero, es decir, un solo peso positivo.

**Ejercicio 7.4** ★★★. Cuatro mitades de cadena de largo $N=100$ tienen medias 0,030; 0,035; 0,040 y 0,045 y la misma varianza 0,0001. Calcula el R-hat partido.

**Pista.** $B=N\cdot\text{varianza muestral de las medias}$, $\widehat{\text{var}}^+=\frac{N-1}NW+\frac BN$.

**Solución.** Las medias tienen media 0,0375 y varianza muestral $(2\cdot0{,}0075^2+2\cdot0{,}0025^2)/3=4{,}1667\cdot10^{-5}$, así que $B=0{,}0041667$ y $B/N=4{,}1667\cdot10^{-5}$. $\widehat{\text{var}}^+=0{,}99\cdot0{,}0001+0{,}0000417=1{,}4067\cdot10^{-4}$ y $\hat R=\sqrt{1{,}4067}=1{,}186$.: las cadenas no se han mezclado.

**Ejercicio 7.5** ★★★. Demuestra que la dinámica exacta de Hamilton, $\dot\theta=\partial H/\partial r$, $\dot r=-\partial H/\partial\theta$, conserva $H$, y que el salto de rana de un paso aplicado a $U(\theta)=\theta^2/2$ con $M=1$ es la transformación lineal $\begin{pmatrix}1-\varepsilon^2/2&\varepsilon\\-\varepsilon+\varepsilon^3/4&1-\varepsilon^2/2\end{pmatrix}$, de determinante 1. ¿Para qué $\varepsilon$ las trayectorias explotan?

**Pista.** Deriva $H(\theta(t),r(t))$ con la regla de la cadena. Para lo segundo, compón los tres cortes con $\nabla U(\theta)=\theta$. Una matriz de determinante 1 tiene autovalores acotados si y solo si su traza está en $[-2,2]$.

**Solución.** $\frac{dH}{dt}=\frac{\partial H}{\partial\theta}\dot\theta+\frac{\partial H}{\partial r}\dot r=\frac{\partial H}{\partial\theta}\frac{\partial H}{\partial r}-\frac{\partial H}{\partial r}\frac{\partial H}{\partial\theta}=0$. Con $U'=\theta$: $r_{1/2}=r-\frac\varepsilon2\theta$, $\theta_1=\theta+\varepsilon r_{1/2}=(1-\frac{\varepsilon^2}2)\theta+\varepsilon r$, $r_1=r_{1/2}-\frac\varepsilon2\theta_1=(-\varepsilon+\frac{\varepsilon^3}4)\theta+(1-\frac{\varepsilon^2}2)r$. El determinante es $(1-\frac{\varepsilon^2}2)^2-\varepsilon(-\varepsilon+\frac{\varepsilon^3}4)=1$. La traza es $2-\varepsilon^2$, que sale de $[-2,2]$ si $\varepsilon>2$: entonces un autovalor tiene módulo mayor que 1 y las trayectorias crecen sin límite, que es una divergencia.

**Ejercicio 7.6** ★★★. Si la posterior es $N(\mu,\sigma^2)$ en una dimensión y $q=N(m,s^2)$, demuestra que $\text{ELBO}(m,s)=\log m(y)-\frac{(m-\mu)^2+s^2}{2\sigma^2}+\log\frac s\sigma+\frac12$ y que se maximiza en $m=\mu$, $s=\sigma$. ¿Por qué en el ejemplo de la planta 6 la $q$ óptima no coincide con la posterior?

**Pista.** $\text{ELBO}=\log m(y)-\operatorname{KL}(q\|\pi)$ y la KL entre normales es $\log\frac\sigma s+\frac{s^2+(m-\mu)^2}{2\sigma^2}-\frac12$.

**Solución.** Sustituyendo la KL en [(7.11)](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#eq:bay07-elbo) sale la fórmula. La derivada en $m$ es $-(m-\mu)/\sigma^2$, nula en $m=\mu$; en $s$, $-s/\sigma^2+1/s$, nula en $s=\sigma$, y el ELBO vale $\log m(y)$: la KL es cero porque la familia contiene a la posterior. Con la planta 6 la posterior en logit es asimétrica: ninguna normal la alcanza y la óptima tiene KL 0,0531.

## Con la IA

### Prompt para la IA: Mi cadena no converge

```
Te voy a pasar la salida de `az.summary` y la descripción de las trazas de un modelo que ajusté en PyMC (o Stan): R-hat, ESS de bulto y de cola, número de divergencias y los avisos que dio el muestreador. Recorre conmigo, en orden, qué puede estar pasando (paso, identificación, multimodalidad, embudo, escalas), qué miraría primero y qué cambio probaría en el modelo antes de pedir más iteraciones. No me des el modelo corregido: hazme preguntas.
```

### Prompt para la IA: Revisa mi demostración del ELBO

```
Te voy a pasar mi deducción de que el logaritmo de la evidencia es igual al ELBO más la divergencia de Kullback-Leibler entre q y la posterior, y de que por eso el ELBO es una cota inferior. Revisa cada igualdad, en particular dónde tomo esperanzas y por qué la KL es no negativa. Señala el primer paso que no se sostiene, sin darme la demostración completa.
```

## La idea clave

La posterior casi nunca tiene fórmula, porque su constante de normalización es una integral sin solución cerrada. Con muestras directas, el error baja como $\sigma/\sqrt S$ en cualquier dimensión; con muestreo de importancia, cada muestra pesa lo que la posterior la prefiere, si las colas de la propuesta cubren las de la posterior. Si no alcanza, una cadena de Metropolis, de Gibbs o hamiltoniana camina por la posterior; el R-hat compara cadenas que salieron de lugares distintos y el ESS descuenta la autocorrelación. Stan y PyMC lo hacen con NUTS desde la sola descripción del modelo, y la inferencia variacional cambia exactitud por rapidez. Con los lotes, todos los caminos llegaron a 0,0375. **La posterior se conoce por sus muestras, y una muestra solo vale si las cadenas convergieron.**

## Pruébate

### Pruébate

- **¿Por qué la constante $m(y)$ no hace falta en Metropolis-Hastings ni en el muestreo de importancia autonormalizado?**
  Respuesta: Porque aparece arriba y abajo en la razón de aceptación o en el cociente de los pesos, y se cancela.
- **¿Cuántas muestras más hacen falta para dividir por 10 el error de Monte Carlo?**
  Respuesta: Cien veces más, porque el error baja como $1/\sqrt S$.
- **¿Qué condición debe cumplir la propuesta del muestreo de importancia?**
  Respuesta: Ser positiva donde la posterior lo es y tener colas más gruesas que ella.
- **¿Qué indica un R-hat de 1,2?**
  Respuesta: Que las cadenas todavía no exploran la misma distribución: no se deben usar las muestras.
- **¿Qué es una divergencia en Monte Carlo hamiltoniano?**
  Respuesta: Una trayectoria del salto de rana en que la energía explota porque el paso es grande para la curvatura de esa zona.
- **¿Por qué la inferencia variacional suele dar intervalos demasiado angostos?**
  Respuesta: Porque minimiza $\operatorname{KL}(q\|\pi)$, que no castiga dejar colas sin cubrir.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Cómo se estima la evidencia $m(y)$ con el muestreo puente (*bridge sampling*) o la integración termodinámica, y por qué el estimador de la media armónica tiene fama de ser el peor del mundo?
   Pista: busca «bridge sampling marginal likelihood harmonic mean estimator».
2. ¿Qué es el Monte Carlo hamiltoniano en variedades de Riemann y qué problema del embudo resuelve?
   Pista: busca «Riemann manifold Hamiltonian Monte Carlo Girolami Calderhead».
3. ¿Cómo funciona el Monte Carlo secuencial (*sequential Monte Carlo*) con temperaturas, y por qué maneja posteriores con varias modas?
   Pista: busca «sequential Monte Carlo samplers tempering Del Moral Doucet Jasra».
4. ¿Qué son los flujos normalizadores (*normalizing flows*) y cómo amplían la familia de la inferencia variacional?
   Pista: busca «variational inference with normalizing flows Rezende Mohamed».

## Para saber más

### Para saber más

- [Stan User's Guide](https://mc-stan.org/docs/stan-users-guide/index.html) · la guía de modelos de Stan, en inglés
- [PyMC: documentación](https://www.pymc.io/projects/docs/en/stable/learn.html) · cursos y ejemplos de PyMC, en inglés
- [ArviZ](https://python.arviz.org/en/stable/) · diagnósticos y gráficas para cualquier muestreador, en inglés
- [Rank-normalization, folding, and localization: an improved R-hat](https://arxiv.org/abs/1903.08008) · Vehtari, Gelman, Simpson, Carpenter y Bürkner, el R-hat y el ESS de hoy, en inglés
- [The No-U-Turn Sampler](https://jmlr.org/papers/v15/hoffman14a.html) · Hoffman y Gelman, el artículo de NUTS, en inglés
- [A Conceptual Introduction to Hamiltonian Monte Carlo](https://arxiv.org/abs/1701.02434) · Betancourt, la geometría detrás del hamiltoniano, en inglés
- [Variational Inference: A Review for Statisticians](https://arxiv.org/abs/1601.00670) · Blei, Kucukelbir y McAuliffe, en inglés
- [Bayesian Workflow](https://arxiv.org/abs/2011.01808) · Gelman y coautores, el flujo de trabajo completo, en inglés
