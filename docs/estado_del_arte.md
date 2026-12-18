# Estado del arte: corrección cinética con presupuesto de actividad

Nadie ha publicado una cota del flujo de producto de la corrección cinética en
función de la actividad dinámica total, ni un converso que valga para toda red de
tasas. La ley $J_{\max}=\tfrac A4[\delta/((m-1)(1-1/F))]^{m-1}$ y los Teoremas 1 a 5
son nuevos. Las otras dos piezas del artículo tienen antecedentes cercanos que hay
que citar y de los que hay que distinguirse: la idea de que discriminar hacia
adelante escapa al costo que paga el descarte ya existe para la energía, y el
análisis de varias máquinas con una sola cota ya se hizo para la disipación. Lo que
no existe es la versión con actividad, la equivalencia exacta $S\leftrightarrow FS$,
y la descomposición de la selectividad observada en frenado y descarte para muchas
máquinas a la vez.

## El eje de la actividad

### Cotas por actividad dinámica

La actividad (tráfico, frenesí) se ha usado como recurso para acotar precisión,
velocidad y respuesta, pero no el flujo de una máquina que discrimina. Las cotas
genéricas acotan la precisión de corrientes ([Di Terlizzi 2018](https://doi.org/10.1088/1751-8121/aaee34) (not read in full)),
la velocidad de evolución ([Shiraishi 2018](https://doi.org/10.1103/PhysRevLett.121.070601) (not read in full)) y la
precisión de la respuesta a perturbaciones ([Liu 2025](https://doi.org/10.1038/s42005-025-01982-w)), y
[Maes 2020](https://doi.org/10.1016/j.physrep.2020.01.002) (not read in full) da el marco del frenesí. Las
fórmulas exactas de respuesta de [Aslyamov 2024](https://doi.org/10.1103/PhysRevLett.132.037101)
expresan la respuesta a una fuerza en términos del tráfico de cada arista, lo que
respalda tomar el tráfico como el recurso cinético natural.

El antecedente más cercano a nuestro Teorema 1 es reciente y lateral.
[Hasegawa 2026](https://doi.org/10.48550/arXiv.2605.24365) acota por abajo el error de
un clasificador binario construido con dos procesos de Markov usando solo la
actividad integrada en el tiempo: con actividad cero el error es 1/2. Es una
decisión en tiempo finito leída en el estado final; no tiene flujo de producto, ni
el piso $F^{-m}$, ni dependencia en el número de etapas, ni se aplica a la plantilla
de Hopfield. [Yang 2026](https://doi.org/10.1103/c8kc-rklj), en *Phys. Rev. Research*,
es el más cercano en espíritu: en la red de cuatro estados de T7 y el ribosoma
muestra que la incorporación y la corrección inútil comparten el tráfico de una
sola arista, un "ancho de banda cinético". Es una desigualdad para una arista de
una red; no hay presupuesto total, ni ley con $m$, ni converso. Nuestro artículo
generaliza ambos: el flujo máximo a error dado, con presupuesto total y para toda
red.

### Cotas por fuerza y por tamaño

El eje que complementamos está bien establecido.
[Owen 2020](https://doi.org/10.1103/PhysRevX.10.011066) acota la respuesta y la
discriminación por la fuerza termodinámica máxima de un ciclo, con la corrección
de Hopfield como ejemplo, y [Owen 2023](https://doi.org/10.1038/s41467-023-36705-8)
acota la sensibilidad por el tamaño del soporte de la perturbación, de donde sale
que la discriminación crece como mucho con una potencia por etapa.
[Liang 2026](https://doi.org/10.48550/arXiv.2608.06368) llega a la misma estructura de
"una potencia de selectividad por punto de control" desde las sensibilidades de
tiempos de primer paso. Ninguno de los tres involucra flujo de producto ni
actividad. [Ptaszyński 2024](https://doi.org/10.1103/PhysRevLett.133.227101) muestra que
la respuesta a perturbaciones de barreras cinéticas se paga en disipación; es el
contraste natural de nuestro Teorema 6, donde frenar no cuesta actividad.

## Velocidad, error y costo en la corrección

### Compromisos energéticos y de velocidad

La corrección cinética nació como un compromiso entre error, energía y retraso
([Hopfield 1974](https://doi.org/10.1073/pnas.71.10.4135) (not read in full)), y la
literatura moderna lo ha cuantificado casi siempre en disipación.
[Murugan 2012](https://doi.org/10.1073/pnas.1119911109) identificó regímenes donde la
corrección cambia velocidad por error, y [Murugan 2014](https://doi.org/10.1103/PhysRevX.4.021016)
mostró que la topología de la red acota el exponente del error.
[Sartori 2015](https://doi.org/10.1103/PhysRevX.5.041039) acotó el error con la
producción de entropía, [Piñeros 2020](https://doi.org/10.1103/PhysRevE.101.022415) situó
a T7 y al ribosoma frente a la relación de incertidumbre termodinámica, y
[Chiuchiù 2023](https://doi.org/10.1088/1367-2630/acc757) (not read in full) calculó
frentes de Pareto de velocidad, error y disipación, con mejores frentes al añadir
etapas. [Çetiner 2026](https://doi.org/10.48550/arXiv.2608.25748) muestra que el lugar
donde se gasta la energía fija la profundidad de la corrección; es una cuestión de
dónde se impulsa la cascada, distinta de nuestro "último punto de control fuerte".

El paralelo energético más directo de nuestra ley es
[Yu 2022](https://doi.org/10.1098/rsif.2021.0883): una cota cerrada de error contra costo
(NTP por producto) para $n$ etapas con discriminación en las tasas de salida, con
diseño óptimo de cocientes uniformes, aplicada a T7, al ribosoma y a IleRS. Nuestro
resultado es su análogo en actividad, con flujo en lugar de costo, converso para
toda red y un óptimo distinto (cadena con el último punto fuerte).

### Discriminación cinética contra energética

La distinción entre discriminar por las tasas de salida (energética) y por las
tasas hacia adelante (cinética) es clásica en esta literatura y hay que alinear
nuestras definiciones con ella. [Sartori 2013](https://doi.org/10.1103/PhysRevLett.110.188101)
la formalizó en un modelo de un paso y clasificó a la polimerasa de T7 como
energética y a Pol γ como cinética; [Pigolotti 2015](https://doi.org/10.1007/s10955-015-1399-2)
mostró que el "ajuste inducido" alcanza errores muy bajos, y
[Poulton 2019](https://doi.org/10.1073/pnas.1808775116) que en el copiado persistente toda
discriminación duradera es cinética. [Chiuchiù 2019](https://doi.org/10.1103/PhysRevLett.123.038101)
clasificó al ribosoma y a un modelo de T7 como discriminadores hacia adelante a
partir de correlaciones entre error y velocidad. Ninguno dice que la discriminación
hacia adelante sea gratis en algún recurso. La tensión con Sartori 2013 se resuelve
por la etapa: ellos ajustan la incorporación en el sitio de polimerización y
nosotros la competencia entre exonucleasa y extensión después del error.

Que discriminar hacia adelante escape al costo del descarte ya está probado para la
energía. [Wong 2018](https://doi.org/10.1103/PhysRevE.98.012420) acota error, velocidad y
disipación cuando la discriminación está solo en las aristas de disociación y da un
ejemplo con discriminación interna que rompe la cota, y
[Ravi 2026](https://doi.org/10.48550/arXiv.2612.11104), publicado el 4 de diciembre,
prueba esa conjetura para toda la clase y construye contraejemplos exactos cuando el
factor catalítico supera al de salida. Nuestro Teorema 6 es la contraparte en
actividad, con una equivalencia exacta ($S$ entra como $F\cdot S$) que ellos no tienen.
La otra mitad, que el descarte cuesta producto correcto, generaliza el compromiso
lineal medido en el ribosoma por [Johansson 2012](https://doi.org/10.1073/pnas.1116480109):
en su esquema la precisión es $A=1+(d-1)\ell$, con $\ell$ la fracción de cognados
rechazados ([Zhang 2015](https://doi.org/10.1073/pnas.1506823112)), que es nuestro
Teorema 3 para un punto de control con igualdad. El teorema lo extiende a cualquier
red con $m$ etapas.

### Frenar después del error

"Frenar" tiene ya otro sentido en la literatura reciente, y hay que definir el
nuestro desde el resumen. [Ravasio 2026](https://doi.org/10.1126/science.adt1275) (not read in full),
en *Science*, propone que la corrección evolucionó por velocidad, porque el atasco
tras un error cuesta más tiempo que corregirlo, y
[Biswas 2026](https://doi.org/10.48550/arXiv.2606.12795) muestra que las fluctuaciones de
esos atascos deciden cuándo la corrección acelera. Ambos hablan del retraso que causa
un error ya incorporado; nosotros, de la extensión lenta del sustrato equivocado
como mecanismo de discriminación.

## Datos de máquinas reales

### Varias máquinas en un mismo plano

El análisis de máquinas reales con un solo marco existe, pero siempre para dos o
tres sistemas y como optimización de un modelo. [Banerjee 2017](https://doi.org/10.1073/pnas.1614838114)
mostró que T7 y el ribosoma optimizan velocidad y no precisión;
[Mallory 2019](https://doi.org/10.1021/acs.jpcb.9b03757) (not read in full) ordenó los
compromisos entre velocidad, disipación, error y ruido en los mismos sistemas; y
[Yu 2020](https://doi.org/10.1021/acs.jpclett.0c01073) encontró a IleRS cerca de una cota
de error contra disipación. [Savir 2013](https://doi.org/10.1016/j.cell.2013.03.032) (not read in full)
argumentó que el paisaje del ribosoma es un decodificador óptimo. Lo nuestro añade
seis máquinas de cuatro clases y descompone la selectividad observada, no la de un
modelo ajustado.

### Polimerasas y la evidencia de frenado

Que la polimerasa se detiene después de un error es conocido desde los trabajos de
Johnson ([Johnson 1993](https://doi.org/10.1146/annurev.bi.62.070193.003345) (not read in full);
[Johnson 2010](https://doi.org/10.1016/j.bbapap.2010.01.006) (not read in full)), y la
fuente de nuestras tablas de T7 lo dice expresamente
([Dangerfield 2022](https://doi.org/10.1016/j.jbc.2022.101627)). Lo que no hacen es separar
la selectividad en frenado y descarte, traducirla en producto perdido, ni comparar
máquinas. [Gaspard 2016](https://doi.org/10.1103/PhysRevE.93.042420) modeló T7 y Pol γ con
exonucleasa y atribuyó la ganancia a que un error frena la siguiente incorporación.
El costo de corregir se ha medido poco: con T4, más actividad de exonucleasa compra
fidelidad a costa de recambio de nucleótidos
([Clayton 1979](https://doi.org/10.1016/S0021-9258%2817%2937742-6) (not read in full);
[Wu 1998](https://doi.org/10.1021/bi980835a) (not read in full)), pero no hay un número
moderno de dNMP por nucleótido incorporado, que es la predicción que hacemos para T7.
La transferencia entre los sitios de polimerasa y exonucleasa depende de los
nucleótidos libres ([Dangerfield 2023](https://doi.org/10.1016/j.jbc.2022.102744) (not read in full)),
lo que hay que leer antes de fijar esa predicción.

### Sintetasas y coronavirus

Para las sintetasas hay acuerdo en que la transferencia no discrimina y el descarte
sí, y antecedentes en costo. [Fersht 1977](https://doi.org/10.1021/bi00624a034) (not read in full)
midió el rechazo de valina por IleRS y argumentó que gran parte de la edición es
previa a la transferencia; un revisor lo sabrá, y conviene basar el caso de descarte
puro en la edición posterior y en enzimas sin edición previa. Para el SARS-CoV-2,
[Baddock 2022](https://doi.org/10.1093/nar/gkab1303) confirma que la exonucleasa no prefiere
los extremos mal apareados y que el complejo de la polimerasa la estimula, y
[Malone 2021](https://doi.org/10.1073/pnas.2102516118) (not read in full) muestra que un extremo
mal apareado se deshilacha y retrocede por el túnel de entrada. Ambos apoyan que la
selectividad venga de la polimerasa. [Mallory 2021](https://doi.org/10.1021/acs.jpclett.1c00190) (not read in full)
ya analizó costo y beneficio de la corrección del coronavirus, lo que afecta el
encuadre pero no la predicción. No encontramos ninguna medición de la extensión de
un cebador mal apareado por nsp12/7/8; el candidato a revisar es
[Ferron 2018](https://doi.org/10.1073/pnas.1718806115) (not read in full).

## Lo que es nuevo y lo que hay que citar

Son nuevos la ley $J_{\max}$ con su converso para toda red, el Teorema 6 con la
equivalencia exacta, la descomposición de la selectividad observada de seis
máquinas en frenado y descarte, y la predicción para el SARS-CoV-2. Hay que
presentar el Teorema 6 como la contraparte en actividad de Wong 2018 y Ravi 2026, el
tope por descarte como generalización del compromiso de Ehrenberg, el plano de
máquinas como extensión de Yu 2022, y definir "frenar" frente a Ravasio 2026. Quedan
por leer completos Ravasio 2026, Dangerfield 2023 y Ferron 2018.
