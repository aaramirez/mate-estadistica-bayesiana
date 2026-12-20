---
titulo: "Familias conjugadas y la familia exponencial"
curso: "Estadística bayesiana"
posicion: "Capítulo 02 de 13"
url: https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
---

# Familias conjugadas y la familia exponencial

*Con la previa Beta(3, 97) y 12 celdas defectuosas en 300, la posterior es Beta(15, 385): bastó sumar las defectuosas a 3 y las buenas a 97. Con las fallas por día pasa lo mismo: la previa Gamma(5, 2) más 127 fallas en 60 días da Gamma(132, 62). Y con la autonomía de 20 baterías, la normal de la previa y la de los datos se combinan pesadas por su precisión. Este capítulo explica por qué en esos casos actualizar es sumar: define las familias conjugadas, demuestra los pares beta-binomial, gamma-Poisson, gamma-exponencial, normal-normal y normal-gamma inversa con su t de Student marginal, prueba que toda familia exponencial tiene una conjugada y muestra cómo las mezclas de conjugadas representan creencias con varias modas.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html.

El material de Matemática está en proceso de curado: puede tener errores.

El [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html) obtuvo la posterior de la tasa de falla multiplicando dos funciones y reconociendo el resultado. Este capítulo estudia cuándo eso es posible siempre, para cualquier dato, y qué hay detrás: la familia exponencial, que ya apareció en Inferencia a propósito de la suficiencia.

**Observación 2.1** (La fábrica). Los datos son los de Celdas Ejemplo, la fábrica ficticia del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html), y salen de `celdas.py` con semilla 2026. Se usan tres conjuntos: `lotes` (12 defectuosas en 300 celdas), `fallas` (las fallas por día de la línea durante 60 días, 127 en total, con media 2,1167; los diez primeros días traen 4, 1, 1, 3, 1, 0, 3, 0, 2 y 5) y `autonomia` (las horas que dura una carga en 20 baterías, con media 11,645 y desviación 0,7068). Los dos últimos son los mismos que el curso de Inferencia analizó con intervalos clásicos.

## Qué es una familia conjugada y por qué ahorra el cálculo

> **Imagínalo así.** Un contador que lleva la caja de una tienda no guarda cada recibo: guarda el saldo. Cada recibo nuevo se suma al saldo y el recibo se archiva. Con una previa conjugada pasa lo mismo: lo que se sabe de la tasa de falla cabe en dos números, y cada lote nuevo se suma a esos dos números.

**Definición 2.2** (familia conjugada). Una familia $\mathcal F$ de distribuciones para $\theta$ es **conjugada** (*conjugate*) del modelo $p(y\mid\theta)$ si, para toda previa $\pi\in\mathcal F$ y todo dato $y$ con evidencia finita y positiva, la posterior $\pi(\theta\mid y)$ también está en $\mathcal F$. Si $\mathcal F$ está indexada por pocos números, los **hiperparámetros** (*hyperparameters*), actualizar es pasar de unos hiperparámetros a otros.

La beta es conjugada de la binomial: eso fue el ejemplo de la fábrica en el [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html). En cambio, una previa normal sobre $p$ no lo es: $\exp\{-(p-\mu)^2/(2s^2)\}\,p^{12}(1-p)^{288}$ no es el núcleo de ninguna normal, porque su logaritmo no es un polinomio de grado 2 en $p$. Tampoco sirve el extremo opuesto: la familia de *todas* las distribuciones es conjugada de cualquier modelo, pero no ahorra nada. Lo valioso es una familia **chica**, con un número fijo de hiperparámetros.

¿Qué se ahorra? Tres integrales. La posterior sale sin integrar. La evidencia $m(y)$, que el [cap. 6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html) necesita para comparar modelos, sale como un cociente de constantes de normalización. Y la predictiva del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html) también tiene fórmula. Sin conjugación, esas tres cosas se calculan con una malla, en una o dos dimensiones, o con muestras ([cap. 7](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html)).

*Diagrama: **Los pares conjugados del capítulo.** Para cada verosimilitud, su parámetro, la previa, la posterior y la predictiva: binomial y beta; Poisson y gamma; exponencial y gamma; normal con varianza conocida y normal; normal con las dos desconocidas y normal-gamma inversa; multinomial y Dirichlet, que es del cap. 13.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#02-diagrama-1))

*Diagrama: **Cómo actualizar según el modelo.** Si la verosimilitud es de una familia exponencial, hay conjugada; si esa conjugada expresa lo que se sabe, se actualiza sumando; si la creencia tiene varias modas, una mezcla de conjugadas; si nada de eso, una malla o muestras de Monte Carlo por cadenas de Markov (MCMC, *Markov chain Monte Carlo*).* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#02-diagrama-2))

## Beta-binomial: la previa como pseudo-observaciones

**Teorema 2.3** (beta-binomial). Si $y\mid p\sim\text{Bin}(n,p)$ y $p\sim\text{Beta}(a,b)$ con $a,b>0$, entonces

$$
p\mid y\sim\text{Beta}(a+y,\;b+n-y),\qquad m(y)=\binom ny\frac{B(a+y,\,b+n-y)}{B(a,b)}.\tag{2.1}
$$

**Demostración · [Teorema 2.3](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#bay02-betabin).** Por Bayes, $\pi(p\mid y)\propto p^{a-1}(1-p)^{b-1}\cdot p^y(1-p)^{n-y}=p^{a+y-1}(1-p)^{b+n-y-1}$ en $(0,1)$, que es el núcleo de la $\text{Beta}(a+y,b+n-y)$; como las dos funciones son densidades proporcionales, son iguales. La evidencia es $m(y)=\int_0^1\binom ny p^y(1-p)^{n-y}\frac{p^{a-1}(1-p)^{b-1}}{B(a,b)}dp=\binom ny\frac{B(a+y,b+n-y)}{B(a,b)}$, por la definición de la función beta. $\blacksquare$

∎

**Corolario 2.4** (la media posterior es un promedio). La media posterior es

$$
E(p\mid y)=\frac{a+y}{a+b+n}=w\,\frac a{a+b}+(1-w)\,\frac yn,\qquad w=\frac{a+b}{a+b+n}.\tag{2.2}
$$

**Demostración · [Corolario 2.4](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#bay02-promedio).** $w\frac a{a+b}=\frac a{a+b+n}$ y $(1-w)\frac yn=\frac n{a+b+n}\cdot\frac yn=\frac y{a+b+n}$; la suma es $\frac{a+y}{a+b+n}$, la media de la $\text{Beta}(a+y,b+n-y)$. $\blacksquare$

∎

La lectura es la del título: la previa $\text{Beta}(a,b)$ actúa como si ya se hubieran visto $a$ defectuosas y $b$ buenas, $a+b$ **pseudo-observaciones** (*pseudo-observations*). El peso de la previa, $w$, es la fracción que esas celdas ficticias representan del total. La cuenta es exacta para la media; para la forma de la densidad, la equivalencia es con $a-1$ y $b-1$ (la uniforme, $a=b=1$, no aporta ninguna celda a la verosimilitud), y por eso la moda posterior es $(a+y-1)/(a+b+n-2)$.

**Ejemplo 2.5** (la fábrica con tres previas). Con 12 defectuosas en 300: la previa de la experiencia, $\text{Beta}(3,97)$, da $\text{Beta}(15,385)$, media 0,0375, con $w=100/400=0{,}25$. La uniforme, $\text{Beta}(1,1)$, da $\text{Beta}(13,289)$, media 0,0430 e intervalo central del 95 % (0,0232; 0,0686). La de Jeffreys, $\text{Beta}(\frac12,\frac12)$, da $\text{Beta}(12{,}5;\,288{,}5)$, media 0,0415 e intervalo (0,0220; 0,0667). Las dos previas «planas» pesan 2 y 1 celdas contra 300: casi no mueven nada, y la media queda cerca de la proporción observada, 0,04. La de la fábrica pesa 100 y tira la media hacia el 3 %. El [cap. 3](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html) discute cuál elegir.

*Diagrama: **La familia beta en una cuadrícula.** Dieciséis densidades con $a$ y $b$ entre ½, 1, 3 y 10: en U con ½ y ½, plana con 1 y 1, simétricas cuando $a=b$, cargadas a la izquierda cuando $a<b$, como la previa de la fábrica, y cada vez más angostas al crecer $a+b$.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#02-diagrama-3))

*Diagrama: **La previa como pseudo-observaciones.** Tres barras de celdas: las 100 ficticias de Beta(3, 97), las 300 reales de los seis lotes y las 400 de la posterior Beta(15, 385). La media posterior, $0{,}25\cdot0{,}03+0{,}75\cdot0{,}04=0{,}0375$.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#02-diagrama-4))

> **Laboratorio interactivo: Arrastra los parámetros a y b de la beta y los conteos observados: la posterior se recalcula y se lee como a + éxitos, b + fracasos**
>
> Mueve $a$, $b$, las defectuosas $y$ y las celdas $n$. La gráfica dibuja la previa, la verosimilitud escalada para que tenga área 1 y la posterior; la barra de abajo cuenta las celdas ficticias de la previa junto a las reales. La lectura escribe la suma $\text{Beta}(a+y;\,b+n-y)$, la media como promedio ponderado y el intervalo del 95 %. Prueba «Solo el lote 1» con la previa de la fábrica y con la uniforme: con 50 celdas, la previa todavía decide mucho.
>
> La barra de abajo cuenta celdas: lo que aporta la previa (a + b «celdas ficticias») y lo que aportan los datos (n celdas reales). La media posterior es el promedio de las dos proporciones, ponderado por esos tamaños.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#02-lab-1

## Gamma-Poisson y gamma-exponencial

**Observación 2.6** (la gamma con forma y tasa). En todo el curso, $\text{Gamma}(\alpha,\beta)$ tiene **forma** (*shape*) $\alpha>0$ y **tasa** (*rate*) $\beta>0$: densidad $\frac{\beta^\alpha}{\Gamma(\alpha)}\lambda^{\alpha-1}e^{-\beta\lambda}$ para $\lambda>0$, media $\alpha/\beta$ y varianza $\alpha/\beta^2$. Es la convención de Inferencia. Ojo con el software: `scipy.stats.gamma(a, scale=1/b)` pide la **escala** $1/\beta$, mientras que `dgamma(x, shape, rate)` de R y `pm.Gamma("l", alpha=a, beta=b)` de PyMC usan la tasa. La **gamma inversa** $\Gamma^{-1}(\alpha,\beta)$ es la ley de $1/\lambda$ con $\lambda\sim\text{Gamma}(\alpha,\beta)$: densidad $\frac{\beta^\alpha}{\Gamma(\alpha)}x^{-\alpha-1}e^{-\beta/x}$ y media $\beta/(\alpha-1)$ si $\alpha>1$.

**Teorema 2.7** (gamma-Poisson). Si $y_1,\dots,y_n\mid\lambda$ son independientes $\text{Poi}(\lambda)$ y $\lambda\sim\text{Gamma}(\alpha,\beta)$, entonces $\lambda\mid y\sim\text{Gamma}(\alpha+S,\ \beta+n)$, con $S=\sum y_i$.

**Demostración · [Teorema 2.7](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#bay02-gampois).** La verosimilitud es $\prod_i e^{-\lambda}\lambda^{y_i}/y_i!\propto\lambda^Se^{-n\lambda}$. Multiplicada por la previa, $\lambda^{\alpha-1}e^{-\beta\lambda}$, da $\lambda^{\alpha+S-1}e^{-(\beta+n)\lambda}$, el núcleo de la $\text{Gamma}(\alpha+S,\beta+n)$. $\blacksquare$

∎

La forma suma los **conteos** y la tasa suma el **número de días**: la previa $\text{Gamma}(\alpha,\beta)$ vale como $\beta$ días ficticios con $\alpha$ fallas. La media posterior es otra vez un promedio: $\frac{\alpha+S}{\beta+n}=\frac{\beta}{\beta+n}\cdot\frac\alpha\beta+\frac n{\beta+n}\cdot\bar y$.

**Proposición 2.8** (la predictiva es binomial negativa). Con $\lambda\mid y\sim\text{Gamma}(\alpha',\beta')$, el conteo de un día nuevo tiene predictiva

$$
P(\tilde y=k\mid y)=\frac{\Gamma(\alpha'+k)}{\Gamma(\alpha')\,k!}\Bigl(\frac{\beta'}{\beta'+1}\Bigr)^{\alpha'}\Bigl(\frac1{\beta'+1}\Bigr)^{k},\qquad k=0,1,2,\dots,\tag{2.3}
$$

una **binomial negativa** (*negative binomial*) con media $\alpha'/\beta'$ y varianza $\frac{\alpha'}{\beta'}\bigl(1+\frac1{\beta'}\bigr)$.

**Demostración · [Proposición 2.8](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#bay02-binneg).** Por la [proposición de la predictiva del cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html), $P(\tilde y=k\mid y)=\int_0^\infty\frac{e^{-\lambda}\lambda^k}{k!}\cdot\frac{\beta'^{\alpha'}}{\Gamma(\alpha')}\lambda^{\alpha'-1}e^{-\beta'\lambda}d\lambda=\frac{\beta'^{\alpha'}}{k!\,\Gamma(\alpha')}\int_0^\infty\lambda^{\alpha'+k-1}e^{-(\beta'+1)\lambda}d\lambda$. La integral es $\Gamma(\alpha'+k)/(\beta'+1)^{\alpha'+k}$, y reordenando sale [(2.3)](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#eq:bay02-binneg). Por la esperanza y la varianza totales, $E(\tilde y)=E(\lambda)=\alpha'/\beta'$ y $\text{Var}(\tilde y)=E(\lambda)+\text{Var}(\lambda)=\alpha'/\beta'+\alpha'/\beta'^2$. $\blacksquare$

∎

**Ejemplo 2.9** (las fallas por día). La línea está diseñada para 2,5 fallas por día y la previa es $\text{Gamma}(5,2)$: media 2,5, con el peso de 2 días. Con 127 fallas en 60 días, la posterior es $\text{Gamma}(132,62)$, media $2{,}1290=\frac{2}{62}\cdot2{,}5+\frac{60}{62}\cdot2{,}1167$, desviación 0,1853 e intervalo central del 95 % (1,7813; 2,5073), parecido al de Garwood de Inferencia, (1,765; 2,518). La probabilidad posterior de que la tasa esté por debajo de la nominal es $P(\lambda<2{,}5\mid y)=0{,}9729$. La predictiva de mañana da $P(0)=0{,}121$, $P(1)=0{,}254$, $P(2)=0{,}268$, $P(3)=0{,}190$, $P(4)=0{,}102$ y $P(5)=0{,}044$. Ojo: la varianza muestral de los conteos, 2,5794, supera a su media, 2,1167, más de lo que la Poisson permite; el [cap. 6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html) compara este modelo con una binomial negativa para los datos.

El mismo par sirve para tiempos. Si la vida de una batería es exponencial con tasa $\lambda$, la gamma vuelve a ser conjugada, con los papeles cambiados.

**Teorema 2.10** (gamma-exponencial). Si $t_1,\dots,t_n\mid\lambda$ son independientes $\text{Exp}(\lambda)$ (densidad $\lambda e^{-\lambda t}$) y $\lambda\sim\text{Gamma}(\alpha,\beta)$, entonces $\lambda\mid t\sim\text{Gamma}(\alpha+n,\ \beta+\sum t_i)$.

**Demostración · [Teorema 2.10](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#bay02-gamexp).** $\prod_i\lambda e^{-\lambda t_i}\cdot\lambda^{\alpha-1}e^{-\beta\lambda}=\lambda^{\alpha+n-1}e^{-(\beta+\sum t_i)\lambda}$. $\blacksquare$

∎

Ahora la forma cuenta las **fallas** y la tasa suma el **tiempo de exposición**. En Inferencia, la fábrica probó 40 baterías en el banco de vida acelerada, con vidas que suman 49 254 horas. Con la previa $\text{Gamma}(2;\,2000)$ para la tasa (media 0,001 fallas por hora), la posterior es $\text{Gamma}(42;\,51\,254)$, y la vida media $\theta=1/\lambda$ tiene media posterior $51\,254/41=1250{,}1$ horas e intervalo del 95 % (921,5; 1693,2) horas.

*Diagrama: **La gamma posterior, día a día.** La previa Gamma(5, 2) y las posteriores tras los días 1, 5, 10 y 60: Gamma(9, 3), Gamma(15, 7), Gamma(25, 12) y Gamma(132, 62), cada vez más angosta, con la línea de 2,5 fallas por día.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#02-diagrama-5))

> **Laboratorio interactivo: Gamma-Poisson: llegan conteos de fallas día a día y mira la gamma posterior actualizarse sumando el conteo a α y uno a β**
>
> «Siguiente día» agrega las fallas de un día en el orden en que llegaron; «Diez días», «Los 60 días» y «Animar» avanzan más rápido. La gráfica dibuja la previa, la posterior y las anteriores en trazo tenue, y abajo las barras de los conteos que ya llegaron. La lectura da la suma, la posterior, su intervalo, $P(\lambda<2{,}5)$ y la predictiva de mañana. Sube $\beta_0$ a 10 con $\alpha_0=25$: la previa vale diez días y tarda en ceder.
>
> Gamma con forma y tasa: media α/β. Cada día suma su conteo a α y suma 1 a β. Los conteos son las 60 fallas por día de la fábrica, en el orden en que llegaron.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#02-lab-3

### Práctica (en la terminal): La posterior gamma, deducida con SymPy

Vas a multiplicar la densidad gamma por la verosimilitud de Poisson con símbolos, integrar y reconocer otra gamma, y luego sustituir las fallas de la fábrica. Trabaja en la carpeta `estadistica-bayesiana` del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html), con el entorno activado:

```
# Windows
cd $HOME\estadistica-bayesiana
.venv\Scripts\activate

# macOS y Linux
cd ~/estadistica-bayesiana
source .venv/bin/activate
```

1. Guarda este programa como `gamma_poisson.py` en la carpeta.

```
"""Gamma por Poisson con SymPy: la posterior de la tasa diaria de fallas es otra gamma.

Uso: python gamma_poisson.py   (en la carpeta estadistica-bayesiana, junto a celdas.py)
"""
import sympy as sp
from celdas import cargar

lam, a, b = sp.symbols("lambda alpha beta", positive=True)
n, S = sp.symbols("n S", positive=True)

# previa Gamma(alpha, beta) con forma y TASA: media alpha/beta
previa = b**a / sp.gamma(a) * lam**(a - 1) * sp.exp(-b * lam)
# verosimilitud de n días con S fallas en total; el factor 1/prod(y_i!) no depende de lambda
verosim = lam**S * sp.exp(-n * lam)

nucleo = sp.powsimp(previa * verosim / (b**a / sp.gamma(a)), force=True)
print("previa x verosimilitud, sin constantes:", nucleo)
area = sp.integrate(nucleo, (lam, 0, sp.oo), conds="none")
print("área:", sp.simplify(area))
posterior = sp.simplify(nucleo / area)
print("posterior:", posterior)

forma, tasa = a + S, b + n
gamma_nueva = tasa**forma / sp.gamma(forma) * lam**(forma - 1) * sp.exp(-tasa * lam)
print("¿es Gamma(alpha + S, beta + n)?", sp.simplify(posterior / gamma_nueva) == 1)
media = sp.simplify(sp.integrate(lam * posterior, (lam, 0, sp.oo), conds="none"))
print("media posterior:", media)

# los datos de la fábrica: previa Gamma(5, 2), media 2,5 fallas por día
d = cargar("fallas")
datos = {a: 5, b: 2, S: int(d["fallas"].sum()), n: len(d)}
print(f"\n{datos[n]} días, {datos[S]} fallas en total")
print("posterior: Gamma(", forma.subs(datos), ",", tasa.subs(datos), ")")
print("media posterior:", media.subs(datos), "=", sp.N(media.subs(datos), 6))
# uno por uno: cada día suma su conteo a la forma y 1 a la tasa
f, t = 5, 2
for dia, y in enumerate(d["fallas"][:5], start=1):
    f, t = f + int(y), t + 1
    print(f"día {dia}: {y} fallas -> Gamma({f}, {t}), media {sp.Rational(f, t)} = {f / t:.4f}")
```

2. Ejecútalo:

```
python gamma_poisson.py
```

**Qué observar:** el producto sin constantes es `lambda**(S + alpha - 1)*exp(-lambda*(beta + n))`, su área es $\Gamma(S+\alpha)/(\beta+n)^{S+\alpha}$ y SymPy confirma que la posterior es $\text{Gamma}(\alpha+S,\beta+n)$, con media $(S+\alpha)/(\beta+n)$. La forma cambia con los **datos**, a través de la suma $S$; la tasa cambia solo con el **tamaño de la muestra** $n$: dos semanas con los mismos días pero más fallas dan la misma tasa y distinta forma. Con la fábrica, 127 fallas en 60 días llevan a $\text{Gamma}(132,62)$ con media $66/31=2{,}12903$, y los cinco primeros días pasan por $\text{Gamma}(9,3)$, $(10,4)$, $(11,5)$, $(14,6)$ y $(15,7)$, con medias 3, 2,5, 2,2, 2,3333 y 2,1429.

## Normal con varianza conocida: la media posterior como promedio ponderado por precisiones

Para la autonomía de una batería, el modelo es normal. Si la variación entre baterías, $\sigma$, se conoce por la experiencia, el único parámetro es la media $\mu$.

**Teorema 2.11** (normal-normal). Si $y_1,\dots,y_n\mid\mu$ son independientes $N(\mu,\sigma^2)$ con $\sigma$ conocida y $\mu\sim N(\mu_0,\tau_0^2)$, entonces $\mu\mid y\sim N(\mu_n,\tau_n^2)$ con

$$
\frac1{\tau_n^2}=\frac1{\tau_0^2}+\frac n{\sigma^2},\qquad \mu_n=\frac{\mu_0/\tau_0^2+n\bar y/\sigma^2}{1/\tau_0^2+n/\sigma^2}.\tag{2.4}
$$

**Demostración · [Teorema 2.11](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#bay02-normal).** La idea: el logaritmo de la posterior es un polinomio de grado 2 en $\mu$, y completar el cuadrado da su media y su varianza.

Como $\sum_i(y_i-\mu)^2=\sum_i(y_i-\bar y)^2+n(\bar y-\mu)^2$ y el primer sumando no depende de $\mu$, la verosimilitud es $\propto\exp\{-\frac n{2\sigma^2}(\mu-\bar y)^2\}$. Con la previa,

$$
-2\log\pi(\mu\mid y)=\frac{(\mu-\mu_0)^2}{\tau_0^2}+\frac{n(\mu-\bar y)^2}{\sigma^2}+c=\Bigl(\frac1{\tau_0^2}+\frac n{\sigma^2}\Bigr)\mu^2-2\mu\Bigl(\frac{\mu_0}{\tau_0^2}+\frac{n\bar y}{\sigma^2}\Bigr)+c'.
$$

Con $P=1/\tau_0^2+n/\sigma^2$ y $Q=\mu_0/\tau_0^2+n\bar y/\sigma^2$, eso es $P\mu^2-2Q\mu+c'=P(\mu-Q/P)^2+c''$. Entonces $\pi(\mu\mid y)\propto\exp\{-\frac P2(\mu-Q/P)^2\}$, el núcleo de $N(Q/P,1/P)$, que es [(2.4)](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#eq:bay02-normal). $\blacksquare$

∎

La **precisión** (*precision*) es el inverso de la varianza, y el teorema dice dos cosas con ella: las precisiones **se suman**, y la media posterior es el **promedio** de la media previa y de $\bar y$, pesadas por sus precisiones. La previa vale lo que $\sigma^2/\tau_0^2$ observaciones.

**Ejemplo 2.12** (la autonomía con σ conocida). Con $\sigma=0{,}9$ h y la previa $N(12;\,0{,}3^2)$ (la ficha técnica promete 12 horas): la precisión de la previa es $1/0{,}09=11{,}11$ y la de las 20 baterías, $20/0{,}81=24{,}69$; la posterior tiene precisión 35,80, desviación 0,1671 y media

$$
\mu_n=\frac{11{,}11\cdot12+24{,}69\cdot11{,}645}{35{,}80}=11{,}7552,
$$

con peso 0,3103 para la previa, que vale $0{,}81/0{,}09=9$ baterías. El intervalo central del 95 % es (11,4276; 12,0827). La predictiva de una batería nueva es $N(11{,}7552;\ 0{,}1671^2+0{,}9^2)$, con desviación 0,9154: casi toda su incertidumbre es la variación entre baterías, no la de $\mu$.

*Diagrama: **Dos campanas y la posterior.** La previa N(12; 0,3²), la verosimilitud de la media muestral N(11,645; 0,9²/20) y la posterior N(11,7552; 0,1671²), entre las dos y más angosta. Al lado, las barras de las precisiones: 11,11 más 24,69 igual a 35,80.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#02-diagrama-6))

> **Laboratorio interactivo: Normal-normal: mueve la precisión de la previa y la de los datos y mira hacia dónde se inclina la media posterior**
>
> Mueve la media y la desviación de la previa, la desviación de una batería, el número de baterías y la media muestral. La gráfica dibuja las tres campanas, y la balanza de abajo reparte el peso de la media posterior entre la previa y los datos. La lectura escribe las precisiones, el promedio ponderado y cuántas baterías vale la previa. Con $\tau_0$ grande, la posterior se pega a la verosimilitud; con $n=1$, a la previa.
>
> La precisión es 1/varianza. La de la previa es 1/τ₀² y la de los datos, n/σ². La posterior suma las dos precisiones y pondera las medias con ellas.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#02-lab-2

## Normal con media y varianza desconocidas: la normal-gamma inversa y la t de Student marginal

Si tampoco se conoce $\sigma^2$, hace falta una previa conjunta para $(\mu,\sigma^2)$. La conjugada no es el producto de una normal y una gamma inversa independientes, sino una en que la incertidumbre sobre $\mu$ crece con $\sigma^2$.

**Definición 2.13** (normal-gamma inversa). El par $(\mu,\sigma^2)$ tiene distribución **normal-gamma inversa** (*normal-inverse-gamma*) $\text{N}\Gamma^{-1}(\mu_0,\kappa_0,\alpha_0,\beta_0)$ si $\sigma^2\sim\Gamma^{-1}(\alpha_0,\beta_0)$ y $\mu\mid\sigma^2\sim N(\mu_0,\sigma^2/\kappa_0)$. Su densidad es

$$
\pi(\mu,\sigma^2)\propto(\sigma^2)^{-\alpha_0-3/2}\exp\Bigl\{-\frac{2\beta_0+\kappa_0(\mu-\mu_0)^2}{2\sigma^2}\Bigr\}.\tag{2.5}
$$

$\kappa_0$ se lee como el número de observaciones ficticias detrás de $\mu_0$.

**Teorema 2.14** (posterior normal-gamma inversa). Si $y_1,\dots,y_n\mid\mu,\sigma^2$ son independientes $N(\mu,\sigma^2)$ y $(\mu,\sigma^2)\sim\text{N}\Gamma^{-1}(\mu_0,\kappa_0,\alpha_0,\beta_0)$, la posterior es $\text{N}\Gamma^{-1}(\mu_n,\kappa_n,\alpha_n,\beta_n)$ con

$$
\kappa_n=\kappa_0+n,\quad \mu_n=\frac{\kappa_0\mu_0+n\bar y}{\kappa_n},\quad \alpha_n=\alpha_0+\frac n2,\quad \beta_n=\beta_0+\frac{(n-1)s^2}2+\frac{\kappa_0n(\bar y-\mu_0)^2}{2\kappa_n},\tag{2.6}
$$

donde $s^2$ es la varianza muestral.

**Demostración · [Teorema 2.14](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#bay02-nig-post).** La verosimilitud es $(\sigma^2)^{-n/2}\exp\{-[(n-1)s^2+n(\bar y-\mu)^2]/(2\sigma^2)\}$, por la misma descomposición de la suma de cuadrados del [Teorema 2.11](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#bay02-normal). Multiplicada por [(2.5)](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#eq:bay02-nig), el exponente de $\sigma^2$ pasa a $-(\alpha_0+n/2)-3/2$ y el numerador del exponencial es $2\beta_0+(n-1)s^2+\kappa_0(\mu-\mu_0)^2+n(\mu-\bar y)^2$. Los dos últimos sumandos cumplen

$$
\kappa_0(\mu-\mu_0)^2+n(\mu-\bar y)^2=\kappa_n(\mu-\mu_n)^2+\frac{\kappa_0n}{\kappa_n}(\bar y-\mu_0)^2,
$$

que se comprueba desarrollando: los coeficientes de $\mu^2$ son $\kappa_0+n=\kappa_n$ a los dos lados; los de $\mu$, $-2(\kappa_0\mu_0+n\bar y)=-2\kappa_n\mu_n$; y los términos constantes, $\kappa_0\mu_0^2+n\bar y^2$ contra $\kappa_n\mu_n^2+\frac{\kappa_0n}{\kappa_n}(\bar y-\mu_0)^2=\frac{(\kappa_0\mu_0+n\bar y)^2+\kappa_0n(\bar y-\mu_0)^2}{\kappa_n}=\frac{(\kappa_0+n)(\kappa_0\mu_0^2+n\bar y^2)}{\kappa_n}$. Así el numerador es $2\beta_n+\kappa_n(\mu-\mu_n)^2$ y la posterior tiene la forma [(2.5)](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#eq:bay02-nig) con los nuevos hiperparámetros. $\blacksquare$

∎

**Corolario 2.15** (la t de Student marginal). Bajo la posterior del [Teorema 2.14](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#bay02-nig-post), la media sola tiene distribución $t$ de Student con $2\alpha_n$ grados de libertad, posición $\mu_n$ y escala $\sqrt{\beta_n/(\alpha_n\kappa_n)}$: $\mu\mid y\sim t_{2\alpha_n}\bigl(\mu_n,\sqrt{\beta_n/(\alpha_n\kappa_n)}\bigr)$. Y $\sigma^2\mid y\sim\Gamma^{-1}(\alpha_n,\beta_n)$.

**Demostración · [Corolario 2.15](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#bay02-t).** La marginal de $\sigma^2$ sale de la definición. Para $\mu$, se integra $\sigma^2$ en [(2.5)](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#eq:bay02-nig) con los parámetros posteriores. Con $C=2\beta_n+\kappa_n(\mu-\mu_n)^2$ y el cambio $u=C/(2\sigma^2)$, $\int_0^\infty(\sigma^2)^{-\alpha_n-3/2}e^{-C/(2\sigma^2)}d\sigma^2=\Gamma(\alpha_n+\tfrac12)\,(C/2)^{-(\alpha_n+1/2)}$. Como función de $\mu$, eso es proporcional a

$$
\Bigl[1+\frac{\kappa_n(\mu-\mu_n)^2}{2\beta_n}\Bigr]^{-(2\alpha_n+1)/2}=\Bigl[1+\frac1\nu\Bigl(\frac{\mu-\mu_n}{e}\Bigr)^2\Bigr]^{-(\nu+1)/2},
$$

con $\nu=2\alpha_n$ y $e^2=\beta_n/(\alpha_n\kappa_n)$, que es el núcleo de la $t_\nu(\mu_n,e)$. $\blacksquare$

∎

La $t$ aparece por la misma razón que en Inferencia: no conocer $\sigma$ engorda las colas. Aquí lo hace promediando normales con distintas varianzas, pesadas por la posterior de $\sigma^2$.

**Ejemplo 2.16** (la autonomía sin conocer σ). Con la previa $\mu_0=12$, $\kappa_0=1$, $\alpha_0=2$, $\beta_0=0{,}81$ (una batería ficticia en 12 horas y una varianza previa con media $0{,}81/1=0{,}81$) y las 20 baterías ($\bar y=11{,}645$, $s^2=0{,}4995$): $\kappa_n=21$, $\mu_n=(12+20\cdot11{,}645)/21=11{,}6619$, $\alpha_n=12$ y $\beta_n=0{,}81+4{,}7453+0{,}0600=5{,}6154$. La media sigue una $t_{24}(11{,}6619;\,0{,}1493)$, con intervalo del 95 % (11,3538; 11,9700); el intervalo $t$ clásico de Inferencia era (11,314; 11,976). La varianza tiene media posterior $5{,}6154/11=0{,}5105$ e intervalo (0,2853; 0,9056).

*Diagrama: **La posterior conjunta de $(\mu,\sigma^2)$.** Curvas de nivel de la normal-gamma inversa posterior, más estiradas hacia varianzas grandes, y arriba la marginal $t_{24}(11{,}6619;\,0{,}1493)$ con su intervalo del 95 %.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#02-diagrama-7))

*Diagrama: **La cuenta de la normal-gamma inversa.** La previa y la muestra entran; salen $\kappa_n$ y $\mu_n$, luego $\alpha_n$ y $\beta_n$ con sus tres sumandos, y al final las dos marginales: la $t$ de la media y la gamma inversa de la varianza.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#02-diagrama-8))

> **Laboratorio interactivo: Calculadora de la normal-gamma inversa: introduce una muestra y sigue los pasos intermedios hasta la t de Student marginal de la media**
>
> Escribe una muestra o usa la de las 20 baterías, y elige $\mu_0$, $\kappa_0$, $\alpha_0$ y $\beta_0$. La lectura sigue los cuatro pasos: la muestra, la media, la varianza y la $t$ marginal, y compara con el intervalo $t$ clásico. La gráfica dibuja la previa marginal de $\mu$, la posterior y, debajo, el intervalo clásico; la segunda, la gamma inversa de $\sigma^2$. Con «Solo las 5 primeras», mira cuánto más ancha queda la $t$ y cuánto pesa la previa.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#02-lab-5

## Teorema: toda familia exponencial tiene una familia conjugada (demostración)

Los cinco pares anteriores no son coincidencias. Todos los modelos son **familias exponenciales** ([Inferencia, cap. 4](https://aaramirez.github.io/mate-inferencia/04-suficiencia-y-familia-exponencial.html)), y en esas familias la conjugada se construye copiando la forma de la verosimilitud.

**Definición 2.17** (familia exponencial). Un modelo es una **familia exponencial** (*exponential family*) con estadístico $T:\mathcal Y\to\mathbb R^k$ si

$$
p(y\mid\theta)=h(y)\exp\{\eta(\theta)\cdot T(y)-A(\theta)\},\tag{2.7}
$$

con $h\ge0$, $\eta(\theta)\in\mathbb R^k$ y $A(\theta)$ la función que hace que la densidad integre 1. Para $n$ datos independientes, la verosimilitud es $\prod_ih(y_i)\cdot\exp\{\eta(\theta)\cdot\sum_iT(y_i)-nA(\theta)\}$, y $\sum_iT(y_i)$ es suficiente.

**Teorema 2.18** (toda familia exponencial tiene conjugada). Para $\chi\in\mathbb R^k$ y $\nu\in\mathbb R$, sea $K(\chi,\nu)=\int\exp\{\eta(\theta)\cdot\chi-\nu A(\theta)\}\,d\theta$, y sea $H=\{(\chi,\nu):K(\chi,\nu)<\infty\}$, que se supone no vacío. La familia

$$
\pi(\theta\mid\chi,\nu)=\frac{\exp\{\eta(\theta)\cdot\chi-\nu A(\theta)\}}{K(\chi,\nu)},\qquad(\chi,\nu)\in H,\tag{2.8}
$$

es conjugada de [(2.7)](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#eq:bay02-famexp): con datos $y_1,\dots,y_n$ de evidencia finita, la posterior es $\pi\bigl(\theta\mid\chi+\sum_iT(y_i),\ \nu+n\bigr)$.

**Demostración · [Teorema 2.18](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#bay02-conj-exp).** La idea: la previa y la verosimilitud son exponenciales de la misma combinación de $\eta(\theta)$ y $A(\theta)$, y al multiplicarlas los coeficientes se suman.

Por Bayes, $\pi(\theta\mid y)\propto\exp\{\eta\cdot\chi-\nu A\}\cdot\exp\{\eta\cdot\textstyle\sum T(y_i)-nA\}=\exp\{\eta(\theta)\cdot(\chi+\sum T(y_i))-(\nu+n)A(\theta)\}$, porque los factores $h(y_i)$ y $1/K(\chi,\nu)$ no dependen de $\theta$. Falta ver que los nuevos hiperparámetros están en $H$, es decir, que ese núcleo tiene área finita. Su área es

$$
K\bigl(\chi+\textstyle\sum T,\,\nu+n\bigr)=K(\chi,\nu)\displaystyle\int\pi(\theta\mid\chi,\nu)\prod_i\frac{p(y_i\mid\theta)}{h(y_i)}\,d\theta=\frac{K(\chi,\nu)\,m(y)}{\prod_ih(y_i)},
$$

finita porque la evidencia lo es (y $h(y_i)>0$ para datos posibles). Dividir el núcleo por esa área da $\pi(\theta\mid\chi+\sum T,\nu+n)$. $\blacksquare$

∎

La recta final de la demostración da además la evidencia en fórmula: $m(y)=\prod_ih(y_i)\cdot K(\chi+\sum T,\nu+n)/K(\chi,\nu)$, un cociente de constantes de normalización, como [(2.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#eq:bay02-betabin). La lectura de los hiperparámetros es la de siempre: $\nu$ es el tamaño de la muestra ficticia y $\chi$, la suma de sus estadísticos. Persi Diaconis y Donald Ylvisaker mostraron en 1979 que, con el parámetro natural, estas previas son las únicas para las que la media posterior de $E(T\mid\theta)$ es lineal en los datos: $\frac{\chi+\sum T(y_i)}{\nu+n}$. Se enuncia sin demostración.

**Ejemplo 2.19** (las tres conjugadas desde el teorema). **Bernoulli.** $p^y(1-p)^{1-y}=\exp\{y\log\frac p{1-p}+\log(1-p)\}$: $T(y)=y$, $\eta=\log\frac p{1-p}$, $A=-\log(1-p)$. La conjugada es $\exp\{\chi\log\frac p{1-p}+\nu\log(1-p)\}=p^\chi(1-p)^{\nu-\chi}$: una $\text{Beta}(\chi+1,\nu-\chi+1)$. **Poisson.** $\frac1{y!}\exp\{y\log\lambda-\lambda\}$: la conjugada es $\lambda^\chi e^{-\nu\lambda}$, una $\text{Gamma}(\chi+1,\nu)$. **Normal con $\sigma$ conocida.** $h(y)\exp\{\frac{\mu}{\sigma^2}y-\frac{\mu^2}{2\sigma^2}\}$: la conjugada es $\exp\{\frac{\chi\mu}{\sigma^2}-\frac{\nu\mu^2}{2\sigma^2}\}$, una $N(\chi/\nu,\ \sigma^2/\nu)$, y la posterior $N\bigl(\frac{\chi+\sum y_i}{\nu+n},\frac{\sigma^2}{\nu+n}\bigr)$ es [(2.4)](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#eq:bay02-normal) con $\tau_0^2=\sigma^2/\nu$.

¿Y los modelos que no son familia exponencial? La uniforme en $(0,\theta)$ tiene conjugada, la Pareto, aunque su soporte depende de $\theta$; pero la mayoría, como la $t$ de Student, la logística o las mezclas de normales, no tienen un estadístico suficiente de dimensión fija ni una conjugada útil. Para ellos está la computación del [cap. 7](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html).

*Diagrama: **De la familia exponencial a su conjugada.** La verosimilitud de $n$ datos, la previa con la misma forma en $\theta$ y la posterior con $\chi+\sum T(y_i)$ y $\nu+n$; abajo, los tres casos: Bernoulli y beta, Poisson y gamma, normal y normal.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#02-diagrama-9))

## Mezclas de conjugadas para previas con varias modas

La previa de la fábrica tiene una sola joroba. Pero supón que el jefe de planta dice: «casi siempre la línea anda en 3 %, pero una de cada cinco veces que la reviso tiene una falla de calibración y sube a 10 %». Ninguna beta tiene dos modas en $(0,1)$ (solo la forma en U, con las dos en los extremos). Una **mezcla** sí.

**Proposición 2.20** (las mezclas de conjugadas son conjugadas). Si $\pi(\theta)=\sum_kw_k\pi_k(\theta)$, con pesos $w_k\ge0$ que suman 1 y cada $\pi_k$ en una familia conjugada, la posterior es la mezcla de las posteriores de cada componente,

$$
\pi(\theta\mid y)=\sum_kw_k'\,\pi_k(\theta\mid y),\qquad w_k'=\frac{w_k\,m_k(y)}{\sum_jw_j\,m_j(y)},\tag{2.9}
$$

donde $m_k(y)=\int p(y\mid\theta)\pi_k(\theta)\,d\theta$ es la evidencia de la componente $k$.

**Demostración · [Proposición 2.20](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#bay02-mezcla).** $p(y\mid\theta)\pi(\theta)=\sum_kw_k\,p(y\mid\theta)\pi_k(\theta)=\sum_kw_k\,m_k(y)\,\pi_k(\theta\mid y)$, por Bayes en cada componente. Integrando en $\theta$, $m(y)=\sum_kw_km_k(y)$. Dividir la primera igualdad por $m(y)$ da [(2.9)](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#eq:bay02-mezcla). $\blacksquare$

∎

Los pesos se actualizan por **qué tan bien predijo cada componente los datos**: es una comparación de modelos en miniatura, la del [cap. 6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html). Y la familia de las mezclas finitas de conjugadas es muy rica: Dalal y Hall mostraron en 1983 que con ellas se aproxima cualquier previa tanto como se quiera.

**Ejemplo 2.21** (línea en orden o falla de calibración). La previa es $0{,}8\,\text{Beta}(3,97)+0{,}2\,\text{Beta}(10,90)$, con media 0,044. Con los 12 de 300, cada componente se actualiza como siempre, a $\text{Beta}(15,385)$ y $\text{Beta}(22,378)$, y los pesos pasan a 0,96 y 0,04: los datos casi descartan la falla de calibración, y la media posterior es 0,0382. Si en cambio un lote de 50 trajera 6 defectuosas, los pesos pasarían a 0,25 y 0,75, y la media a 0,0949. Con 21 de 300 (proporción 0,07, en el medio) quedarían 0,54 y 0,46: las dos jorobas siguen vivas.

*Diagrama: **Una mezcla de dos betas como previa.** La previa con dos jorobas y la posterior con 12 de 300, que se queda con la de 3 % (pesos 0,96 y 0,04), y con 6 de 50, que se queda con la de 10 % (0,25 y 0,75).* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#02-diagrama-10))

> **Laboratorio interactivo: Mezcla de dos betas como previa: mueve los pesos y los datos y mira cuál de las dos modas sobrevive en la posterior**
>
> Mueve el peso previo de «línea en orden», la tasa típica de la falla de calibración y los datos. La gráfica dibuja la previa mezcla, la posterior mezcla y sus dos componentes ya pesadas. La lectura da los pesos posteriores, el cociente de las evidencias y la media. Busca la proporción observada en que los pesos quedan mitad y mitad con 300 celdas, y repite con 50: con menos datos, la previa decide más.
>
> Dos hipótesis sobre la línea: «en orden», Beta(3, 97), alrededor de 3 %, y «falla de calibración», una beta con el mismo peso de 100 celdas alrededor de la tasa que elijas. Cada componente se actualiza como siempre; los pesos cambian según qué tan bien predijo cada una los datos.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#02-lab-4

> **En la práctica.** **Conjugadas en los sistemas de hoy.** Las plataformas de pruebas A/B calculan la posterior beta de cada tasa de conversión con la fórmula de este capítulo, sin muestreo, y la actualizan en cada consulta. En confiabilidad, la pareja gamma-Poisson es el modelo estándar para tasas de falla de equipos con datos de muchas plantas: las bases de datos de la industria publican tasas en forma de previas gamma, y cada operador las actualiza con sus propias horas y fallas. El filtro de Kalman del [cap. 12](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html) es el teorema normal-normal aplicado en cada paso de tiempo. En el software, `scipy.stats` tiene `beta`, `gamma`, `invgamma`, `betabinom` y `nbinom`; PyMC y Stan no necesitan conjugadas, pero se usan para comprobar contra ellas ([cap. 7](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html)).

## Ejercicios

**Ejercicio 2.1** ★☆☆. Con la previa de Jeffreys $\text{Beta}(\frac12,\frac12)$ y 12 defectuosas en 300, escribe la posterior, su media y el peso de la previa en esa media.

**Pista.** Suma $y$ al primer parámetro y $n-y$ al segundo; $w=(a+b)/(a+b+n)$.

**Solución.** $\text{Beta}(12{,}5;\,288{,}5)$, media $12{,}5/301=0{,}0415$, con $w=1/301=0{,}0033$.

**Ejercicio 2.2** ★☆☆. Con la previa $\text{Gamma}(5,2)$ y los diez primeros días (4, 1, 1, 3, 1, 0, 3, 0, 2, 5), ¿cuál es la posterior de la tasa diaria y su media?

**Pista.** $S=20$ y $n=10$.

**Solución.** $\text{Gamma}(25,12)$, media $25/12=2{,}0833$.

**Ejercicio 2.3** ★★☆. Con la posterior $\text{Gamma}(132,62)$, calcula la probabilidad predictiva de que mañana no haya ninguna falla y compárala con la de una Poisson con $\lambda$ fija en la media posterior.

**Pista.** Con $k=0$, [(2.3)](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#eq:bay02-binneg) se reduce a $(\beta'/(\beta'+1))^{\alpha'}$.

**Solución.** $(62/63)^{132}=e^{132\log(62/63)}=e^{-2{,}112}=0{,}121$. La Poisson con $\lambda=2{,}1290$ da $e^{-2{,}129}=0{,}119$: un poco menos, porque no incluye la incertidumbre sobre $\lambda$.

**Ejercicio 2.4** ★★☆. En el ejemplo de la autonomía con $\sigma=0{,}9$ y la previa $N(12;\,0{,}3^2)$, ¿cuántas baterías hay que medir para que la desviación posterior de $\mu$ baje a 0,1 h?

**Pista.** La precisión posterior debe ser $1/0{,}1^2=100$.

**Solución.** $11{,}11+n/0{,}81\ge100$ da $n\ge0{,}81\cdot88{,}89=72$ baterías.

**Ejercicio 2.5** ★★☆. Demuestra que si $\lambda\sim\text{Gamma}(\alpha,\beta)$ con $\alpha>1$, entonces $E(1/\lambda)=\beta/(\alpha-1)$, y úsalo para la vida media de las 40 baterías con la posterior $\text{Gamma}(42;\,51\,254)$.

**Pista.** $\int_0^\infty\lambda^{-1}\frac{\beta^\alpha}{\Gamma(\alpha)}\lambda^{\alpha-1}e^{-\beta\lambda}d\lambda$ es la constante de una $\text{Gamma}(\alpha-1,\beta)$, salvo factores.

**Solución.** $E(1/\lambda)=\frac{\beta^\alpha}{\Gamma(\alpha)}\cdot\frac{\Gamma(\alpha-1)}{\beta^{\alpha-1}}=\frac\beta{\alpha-1}$, usando $\Gamma(\alpha)=(\alpha-1)\Gamma(\alpha-1)$. Para las baterías, $51\,254/41=1250{,}1$ horas.

**Ejercicio 2.6** ★★★. Demuestra que, bajo la posterior normal-gamma inversa, la predictiva de una batería nueva es $t_{2\alpha_n}\bigl(\mu_n,\sqrt{\beta_n(1+1/\kappa_n)/\alpha_n}\bigr)$, y calcula su intervalo del 95 % con las 20 baterías.

**Pista.** Dado $\sigma^2$, $\tilde y=\mu+\varepsilon$ con $\mu\mid\sigma^2\sim N(\mu_n,\sigma^2/\kappa_n)$ y $\varepsilon\sim N(0,\sigma^2)$ independientes. Después integra $\sigma^2$ como en el [Corolario 2.15](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#bay02-t).

**Solución.** Dado $\sigma^2$, $\tilde y\sim N(\mu_n,\sigma^2(1+1/\kappa_n))$. Esto tiene la forma de [(2.5)](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#eq:bay02-nig) con $\kappa_n$ cambiado por $\kappa_n/(1+\kappa_n)$, así que la misma integral da $t_{2\alpha_n}(\mu_n,\sqrt{\beta_n(1+\kappa_n)/(\alpha_n\kappa_n)})$. Con los datos, escala $\sqrt{5{,}6154\cdot22/(12\cdot21)}=0{,}7002$, y el intervalo es $11{,}6619\pm2{,}0639\cdot0{,}7002=(10{,}217;\ 13{,}107)$ horas.

**Ejercicio 2.7** ★★★. El número de celdas que hay que probar hasta encontrar la primera defectuosa es geométrico: $P(N=k\mid p)=(1-p)^{k-1}p$, $k=1,2,\dots$. Escríbelo como familia exponencial, encuentra su conjugada con el [Teorema 2.18](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#bay02-conj-exp) y da la posterior para $N_1,\dots,N_r$ observados.

**Pista.** $(1-p)^{k-1}p=\exp\{(k-1)\log(1-p)+\log p\}$.

**Solución.** $T(k)=k-1$, $\eta=\log(1-p)$, $A=-\log p$. La conjugada es $\exp\{\chi\log(1-p)+\nu\log p\}=p^\nu(1-p)^\chi$, una $\text{Beta}(\nu+1,\chi+1)$. Con previa $\text{Beta}(a,b)$, la posterior es $\text{Beta}\bigl(a+r,\ b+\sum_i(N_i-1)\bigr)$: se suman las defectuosas encontradas y las buenas que hubo antes de cada una, como en la binomial, de acuerdo con el principio de verosimilitud del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html).

**Ejercicio 2.8** ★★★. En la mezcla $0{,}8\,\text{Beta}(3,97)+0{,}2\,\text{Beta}(10,90)$ con 12 de 300, calcula el cociente de evidencias $m_1(y)/m_2(y)$ y comprueba los pesos posteriores 0,96 y 0,04.

**Pista.** El coeficiente binomial se cancela: $m_1/m_2=\frac{B(15,385)/B(3,97)}{B(22,378)/B(10,90)}$. Calcúlalo con `scipy.special.betaln`.

**Solución.** $\log(m_1/m_2)=[\text{betaln}(15,385)-\text{betaln}(3,97)]-[\text{betaln}(22,378)-\text{betaln}(10,90)]=1{,}79$, así que $m_1/m_2=6{,}0$. Los pesos son $\frac{0{,}8\cdot6{,}0}{0{,}8\cdot6{,}0+0{,}2}=0{,}96$ y $0{,}04$.

## Con la IA

### Prompt para la IA: Mi conjugada

```
Te voy a describir un dato que mido en mi trabajo (un conteo por día, una proporción, un tiempo hasta una falla, una medida continua) y lo que sé de antemano sobre él. Ayúdame a elegir el modelo, a ver si es familia exponencial, a encontrar su conjugada y a traducir lo que sé en hiperparámetros como pseudo-observaciones. Después, muéstrame la actualización con un ejemplo de números.
```

### Prompt para la IA: Revisa mi cuenta de la normal-gamma inversa

```
Te voy a pasar mi deducción de βₙ = β₀ + (n − 1)s²/2 + κ₀n(ȳ − μ₀)²/(2κₙ) completando el cuadrado. Revisa la identidad de los dos cuadrados en μ y el paso a la t marginal. Señala el primer error sin darme la deducción completa.
```

## La idea clave

Una familia de previas es conjugada si la posterior queda en la misma familia; entonces la inferencia se reduce a sumar los datos a los hiperparámetros. La beta suma defectuosas y buenas; la gamma suma conteos y días, o fallas y horas; la normal suma precisiones y promedia las medias con ellas; la normal-gamma inversa hace lo mismo con la media y la varianza a la vez y deja una $t$ de Student para la media. Todo viene de la familia exponencial: su conjugada copia la forma de la verosimilitud y la actualización suma el estadístico suficiente. Cuando la creencia tiene varias modas, una mezcla de conjugadas sigue teniendo fórmula, con pesos que premian a la componente que mejor predijo. **Con una previa conjugada, actualizar es sumar: los datos se suman a los parámetros de la previa.**

## Pruébate

### Pruébate

- **¿Qué significa que la beta sea conjugada de la binomial?**
  Respuesta: Que con previa beta y datos binomiales la posterior vuelve a ser beta, cualquiera que sea el dato.
- **¿Qué representa $a+b$ en una previa $\text{Beta}(a,b)$?**
  Respuesta: El número de celdas ficticias que vale la previa, su peso frente a las $n$ reales.
- **En la gamma-Poisson, ¿qué parámetro cambia con los conteos y cuál solo con el número de días?**
  Respuesta: La forma suma los conteos; la tasa suma el número de días.
- **¿Por qué la predictiva de mañana es binomial negativa y no Poisson?**
  Respuesta: Porque promedia Poisson con distintas tasas, pesadas por la posterior gamma, y eso agrega varianza.
- **En la normal-normal, ¿qué se suma y qué se promedia?**
  Respuesta: Se suman las precisiones y se promedian las medias, pesadas por sus precisiones.
- **¿De dónde sale la $t$ de la normal-gamma inversa?**
  Respuesta: De integrar la varianza desconocida: es una mezcla de normales con varianza gamma inversa.
- **En una mezcla de conjugadas, ¿qué hace que un peso suba?**
  Respuesta: Que esa componente haya predicho mejor los datos, es decir, que tenga mayor evidencia.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Por qué la predictiva de un tiempo exponencial con previa gamma es una distribución de Lomax (Pareto de tipo II), y qué colas tiene?
   Pista: busca «Lomax distribution gamma mixture of exponentials».
2. ¿Qué es la distribución de Wishart inversa y por qué es la conjugada de la matriz de covarianza de una normal multivariante?
   Pista: busca «inverse Wishart conjugate prior covariance matrix».
3. ¿Qué dice el teorema de Pitman, Koopman y Darmois sobre los modelos con estadístico suficiente de dimensión fija?
   Pista: busca «Pitman–Koopman–Darmois theorem sufficient statistic».
4. ¿Qué es el muestreo de Thompson (*Thompson sampling*) y por qué la conjugación beta-binomial lo vuelve tan barato?
   Pista: busca «Thompson sampling Beta Bernoulli bandit».
5. ¿Qué condición exacta piden Diaconis e Ylvisaker para que la media posterior sea lineal en los datos?
   Pista: busca «Diaconis Ylvisaker 1979 conjugate priors for exponential families».

## Para saber más

### Para saber más

- [Conjugate prior](https://en.wikipedia.org/wiki/Conjugate_prior) · definición y la tabla completa de pares conjugados, en inglés
- [Exponential family](https://en.wikipedia.org/wiki/Exponential_family) · la familia exponencial, sus parámetros naturales y su conjugada, en inglés
- [Normal-inverse-gamma distribution](https://en.wikipedia.org/wiki/Normal-inverse-gamma_distribution) · la previa conjugada de la normal con media y varianza desconocidas, en inglés
- [A Compendium of Conjugate Priors](https://www.johndcook.com/CompendiumOfConjugatePriors.pdf) · el compendio de Daniel Fink, con las fórmulas de cada par, en inglés
- [Conjugate Bayesian analysis of the Gaussian distribution](https://www.cs.ubc.ca/~murphyk/Papers/bayesGauss.pdf) · las cuentas de la normal, paso a paso, de Kevin Murphy, en inglés
- [SymPy stats](https://docs.sympy.org/latest/modules/stats.html) · el módulo de probabilidad simbólica de SymPy, en inglés
- [scipy.stats.nbinom](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.nbinom.html) · la binomial negativa en SciPy, en inglés
