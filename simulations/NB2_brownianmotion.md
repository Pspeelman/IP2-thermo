---
jupyter:
  jupytext:
    text_representation:
      extension: .md
      format_name: markdown
      format_version: '1.3'
      jupytext_version: 1.19.5
  kernelspec:
    display_name: Python 3 (ipykernel)
    language: python
    name: python3
---

# NB 2: Brownian motion

```python
import numpy as np
import matplotlib.pyplot as plt
```

```{warning}
Vergeet niet naar main te gaan, te pullen, een nieuwe branch te maken vanaf main en daarin verder te werken!
```


## Recap en uitbreiding

Je hebt al gezien hoe je een botsend deeltjesmodel maakt. Je startte toen met 1 of 2 deeltjes en kan dit uitbreiden naar ~100 deeltjes. Daarbij is het logisch om gebruik te maken van classes.

Voor het maken van een simulatie van gasmoleculen in een gesloten volume zal je logischerwijs de volgende stappen doorlopen:
1. bepalen van initiële condities
2. definiëren van de deeltjes
3. definiëren van volume met randvoorwaarden
4. simulaties bestaande uit:
    - bepaling van positie van deeltjes
    - controleren op onderlinge botsingen 
    - controleren op botsingen met wanden
    - aanpassen van eigenschappen zoals totaal volume of temperatuur
    - opslaan van gegevens
    
```{note}
Alhoewel het interessant is om steeds een animatie te maken van de beweging van de deeltjes, vraagt dit veel rekentijd. Je kan ook regelmatig een plot maken om te controleren of het programma werkt zoals je verwacht.
```


### De initiële condities

In onze simulatie gaan we uit van een aantal aannames. Bij deze aannames wil je dat de simulatie een voorspellende waarde heeft voor een reëel systeem, maar ook dat de benodigde rekenkracht voor het uitvoeren van de simulatie op te brengen is. We kiezen daarom voor de volgende condities:

- Onze model heeft een beperkt en constant aantal deeltjes.
- We maken gebruik van een 2D simulatie.
- De deeltjes voelen geen onderlinge kracht en ondergaan alleen elastische botsingen.
- (tijdens simuleren) De tijdstap is voldoende klein. (d.w.z. de afgelegde weg $v_0*dt$ is klein in vergelijking met de diameter van de deeltjes, zodat we geen botsingen missen)

Hieronder geven we een aantal constanten voor onze code. Om de simulatie straks te kunnen interpreteren, vergelijken we deze eerst met een realistische situatie:

```{exercise} Lucht in een fietsband
:label: ex-recap-1

Als model gaan we uit van een deel van het volume van een fietsband die onder een druk van 10 bar staat. Laat zien dat het gemiddelde volume $V_{molecuul}$ ongeveer overeenkomt met een kubus met ribben van $1.6 \; \mathrm{nm}$ is. Het antwoord gebruik je zo direct in de code hieronder. 
```

```{solution} ex-recap-1
Uit de ideale gaswet \(pV=Nk_BT\) volgt voor het gemiddelde volume per molecuul:

$$
V_{\text{molecuul}}=\frac{V}{N}=\frac{k_BT}{p}.
$$

We nemen kamertemperatuur \(T=293\ \mathrm{K}\) en gebruiken \(p=10\ \mathrm{bar}=10^6\ \mathrm{Pa}\). Daarmee:

$$
V_{\text{molecuul}}
=\frac{1{,}380649\cdot10^{-23}\cdot293}{10^6}
\approx4{,}05\cdot10^{-27}\ \mathrm{m^3}.
$$

De ribbe van een kubus met dit volume is:

$$
a=\sqrt[3]{V_{\text{molecuul}}}
\approx1{,}59\cdot10^{-9}\ \mathrm{m}
\approx1{,}6\ \mathrm{nm}.
$$
```
De simulatie die we gaan maken bevat maar twee dimensies. We kunnen het oppervlak per deeltje in deze simulatie daarom kiezen als het zojuist berekende $V_\text{molecuul}^{2/3}$.

Voor de gemiddelde snelheid, $v$, van een molecuul geldt dat

$$
    \frac{1}{2}m\left< v^2\right> = \frac{f}{2} k_B T.
$$

Hierbij is $m$ de massa van het deeltje, $f$ het aantal dimensies, $k_B$ de constante van Boltzmann en $T$ de temperatuur.

```{exercise} Snelheid van een gasmolecuul
:label: ex-recap-2
Laat zien dat de snelheid van een gasmolecuul bij kamertemperatuur in twee dimensies ongeveer $4\cdot 10^2 \, \mathrm{m/s}$ is.
Ook deze heb je hierna nodig.
```

```{solution} ex-recap-2
Uit de gegeven formule volgt:

$$
v_{\mathrm{rms}}=\sqrt{\langle v^2\rangle}
=\sqrt{\frac{f k_B T}{m}}.
$$

Voor twee dimensies gebruiken we \(f=2\). Met kamertemperatuur \(T=293\ \mathrm{K}\) en een gemiddelde massa van een luchtmolecuul van ongeveer \(m=4{,}8\cdot10^{-26}\ \mathrm{kg}\) vinden we:

$$
v_{\mathrm{rms}}
=\sqrt{\frac{2\cdot1{,}380649\cdot10^{-23}\cdot293}
{4{,}8\cdot10^{-26}}}
\approx411\ \mathrm{m/s}
\approx4\cdot10^2\ \mathrm{m/s}.
$$

Dit is de kwadratisch gemiddelde snelheid.
```
```{exercise} Radius
:label: ex-recap-3
In de python cell hieronder staan enkele waarden gegeven. Het aantal deeltjes $N=40$ is beperkt, dit om de rekentijd van het model te beperken. 
```

```{solution} ex-recap-3
De simulatie bevat 40 deeltjes. De straal van elk deeltje is 0,3 en de breedte van de doos is 10, beide uitgedrukt in dezelfde simulatie-lengte-eenheid. De diameter is dus 0,6: dit is 6% van de breedte van de doos. Het beperkte aantal deeltjes houdt de rekentijd beheersbaar.
```
```{exercise} DT
:label: ex-recap-4
Bekijk de waarde van `DT`. Hoe zorgt deze waaarde ervoor dat het onwaarschijnlijk is dat een botsing gemist wordt? Zet in het groene commentaar bij elke constante in welk eenheid deze wordt weergegeven.
```
De tijdstap is:

$$
DT=0{,}1\frac{RADIUS}{V_0}=0{,}03.
$$

Een deeltje met snelheid \(V_0\) legt per tijdstap een afstand af van:

$$
V_0\,DT=0{,}1\,RADIUS.
$$

Dit is slechts 5% van de diameter van het deeltje. Daardoor is de verplaatsing per stap klein en wordt de kans kleiner dat een botsing wordt overgeslagen. Als de snelheden tijdens de simulatie groter worden, moet opnieuw worden gecontroleerd of de tijdstap klein genoeg is.

Onze simulatie modelleert dus een klein systeem zonder rekening te houden met de kracht tussen de luchtmoleculen. Je zult zien dat we toch al behoorlijk wat van de processor vragen om deze berekeningen te doen. Om een meer realistische modelsimulatie te maken is daarom een serieuze uitdaging, die veel wiskunde en programmeerervaring vraagt. Op dit ogenblik wordt dit bijvoorbeeld gevraagd bij een van de eerste opdrachten van het vak 'Computational Physics' van de master Applied Physics. 

```python tags=["NB2_init"] editable=true slideshow={"slide_type": ""}
BOX_SIZE_0 = 10          # Breedte en hoogte: simulatie-lengte-eenheid
N = 40                  # Aantal deeltjes: geen eenheid
V_0 = 1                 # Snelheid: lengte-eenheid per tijdseenheid
RADIUS = 0.3            # Straal: simulatie-lengte-eenheid
DT = 0.1 * RADIUS / V_0  # Tijdstap: simulatie-tijdseenheid
```

<!-- #region -->




### Particle class
Ons `ParticleClass` definieert van een deeltje de massa $m$, snelheid $v$, positie $r$, en straal $R$. De positie moet per tijdstap bepaald worden. 

Nieuw aan `ParticleClass` zijn twee properties, nl. `momentum` en `kin_energy`. Een property is eigenlijk een variabele die samenhangt met de waarde van andere variabelen binnen de klasse. Om de interne consistentie te bewaren moet je de juiste waarde van deze variabele dus telkens afleiden en dat doe je met een functie. Zo geeft `kin_energy` de kinetische energie terug van het deeltje door die af te leiden van de variabelen `m` en `v`.

Buiten `ParticleClass` voegen we twee functies toe, die je ook al hebt gezien. De eerste heet `collide_detection` en detecteert of twee deeltjes onderling overlappen en dus botsen. De tweede heet `particle_collision` en berekent de nieuwe snelheden van de twee deeltjes ten gevolge van hun botsing.
<!-- #endregion -->

```python editable=true slideshow={"slide_type": ""} tags=["NB2_init"]
# Maken van de class
class ParticleClass:
    def __init__(self, m, v, r, R):
        """ maakt een deeltje (constructor) """
        self.m = m                         
        self.v = np.array(v, dtype=float)  
        self.r = np.array(r, dtype=float)  
        self.R = R

    def update_position(self):
        """ verandert positie voor één tijdstap """
        self.r += self.v * DT 
            
    @property
    def momentum(self):
        return self.m * self.v
    
    @property
    def kin_energy(self):
        return 1/2 * self.m * np.dot(self.v, self.v)
    
def collide_detection(p1: ParticleClass, p2: ParticleClass) -> bool:
    """ Geeft TRUE als de deeltjes overlappen """
    dx = p1.r[0]-p2.r[0]
    dy = p1.r[1]-p2.r[1]
    rr = p1.R + p2.R
    return  dx**2+dy**2 < rr**2 
    #Note: np.linalg.norm(p1.r - p2.r) < (p1.R + p2.R) had ook gekund, maar is veel langzamer. Controleer zelf!

def particle_collision(p1: ParticleClass, p2: ParticleClass):
    """ past snelheden aan uitgaande van overlap """
    m1, m2 = p1.m, p2.m
    delta_r = p1.r - p2.r
    delta_v = p1.v - p2.v
    dot_product = np.dot(delta_r, delta_v)

    # Als deeltjes van elkaar weg bewegen dan geen botsing
    if dot_product >= 0: # '='-teken voorkomt ook problemen als delta_r == \vec{0}
        return
        
    distance_squared = np.dot(delta_r, delta_r) 
    # Botsing oplossen volgens elastische botsing in 2D
    p1.v -= 2 * m2 / (m1 + m2) * dot_product / distance_squared * delta_r
    p2.v += 2 * m1 / (m1 + m2) * dot_product / distance_squared * delta_r
```

### Volume en randvoorwaarden

Voor het volume maken we gebruik van het oppervlak van een `pyplot`, net zoals we dat in de vorige werkbladen gedaan hebben. Daar is op dit ogenblik niets anders voor nodig dan een functie die de deeltjes laat botsen met de wanden.

Je hebt hiervoor al een voorbeeld van gezien, maar hieronder gebruiken we een andere vorm. Als je code ontwikkelt is het zaak om regelmatig en structureel te controleren of je code klopt. Het maakt daarbij niet uit of de code door jezelf is gemaakt, door een ander (zoals de docent) is aangeboden of van een generatieve AI komt. Hoe langer je code toevoegt zonder een controle uit te voeren hoe groter de kans is dat je fout op fout stapelt en niet meer kan traceren wat er precies mis is. 

We maken gebruik van een truc die in veel simulaties wordt gebruikt: we maken gebruik van periodieke randvoorwaarden. In dit geval wil dit zeggen dat een deeltje dat botst met de wand aan de ene kant van het volume, aan de andere kant verschijnt met exact dezelfde snelheid. Op deze manier verandert de snelheid van een deeltje niet bij het botsen met de wand en blijven alle behoudswetten gelden. Die behoudswetten kunnen we straks goed controleren.

```python editable=true slideshow={"slide_type": ""} tags=["NB2_init"]
def box_collision(particle: ParticleClass):
    ''' botsing met wanden geeft periodieke randvoorwaarden '''
    for i in range(2):
        if particle.r[i] > BOX_SIZE_0 / 2:
            particle.r[i] -= BOX_SIZE_0 
        elif particle.r[i] < -BOX_SIZE_0 / 2:
            particle.r[i] += BOX_SIZE_0
```

### Maken van de simulatie

Nu dat we alle benodigde functies hebben, kunnen we ze in de juiste structuur zetten om de simulatie uit te voeren.


#### Bepaling positie deeltjes

Eerst moeten we alle deeltjes aanmaken en de startwaardes van hun variabelen invoeren:


```{exercise}
:label: ex-recap-5
Leg uit dat d.m.v. onderstaande code de deeltjes allemaal dezelfde snelheid hebben en uniform verdeeld zijn over de box.
```

```{solution} ex-recap-5
Alle deeltjes hebben dezelfde snelheidsgrootte V_0.
De verticale snelheid wordt zo gekozen dat
$v_x^2+v_y^2=V_0^2$. De bewegingsrichtingen verschillen wel.

De x- en y-posities worden onafhankelijk uniform gekozen tussen
$-\mathrm{BOX\_SIZE\_0}/2+\mathrm{RADIUS}$ en
$\mathrm{BOX\_SIZE\_0}/2-\mathrm{RADIUS}$.
Daardoor zijn de startposities uniform willekeurig verdeeld over
het toegestane gebied. Dat betekent niet dat ze precies even ver
uit elkaar staan.
```
```python tags=["NB2_init"] editable=true slideshow={"slide_type": ""}
def create_particles(particles):
    ''' Leegmaken en opnieuw aanmaken van deeltjes '''
    particles.clear()
    for i in range(N):
        vx = np.random.uniform(-V_0, V_0)
        vy = np.random.choice([-1, 1]) * np.sqrt(V_0**2 - vx**2)        
        pos = np.random.uniform(-BOX_SIZE_0/2 + RADIUS, BOX_SIZE_0/2 - RADIUS, 2)
        particles.append(ParticleClass(m=1.0, v=[vx, vy], r=pos, R=RADIUS))
```

#### Controleren op onderlinge botsingen

Om de botsingen van alle deeltjes goed te verwerken moeten we controleren welke paren deeltjes met elkaar moeten botsen en deze botsingen één keer uitvoeren. 


```{exercise}
:label: ex-recap-6
Leg uit hoe er in onderstaande code wordt voorkomen dat de botsing tussen twee deeltjes dubbel wordt uitgevoerd.
```

```{solution} ex-recap-6
De binnenste lus begint bij `j = i + 1`. Daardoor wordt elk paar deeltjes per tijdstap maar één keer gecontroleerd. Het paar (0, 1) wordt bijvoorbeeld wel bekeken, maar het omgekeerde paar (1, 0) niet. Ook wordt een deeltje niet met zichzelf vergeleken.
```
```python editable=true slideshow={"slide_type": ""} tags=["NB2_init"]
def handle_collisions(particles):
    """ alle onderlinge botsingen afhandelen voor deeltjes in lijst """
    num_particles = len(particles)
    for i in range(num_particles):
        for j in range(i+1, num_particles):
            if collide_detection(particles[i], particles[j]):
                particle_collision(particles[i], particles[j])
```

#### Controleren op botsingen met wanden

Voor het bepalen of deeltjes botsen met de wanden maken we gebruik van de functie die we net hebben aangepast.

```python editable=true slideshow={"slide_type": ""} tags=["NB2_init"]
def handle_walls(particles):
    ''' botsing met wanden controleren voor alle deeltjes in volume '''
    for p in particles:
        box_collision(p)
```

#### Integreren in tijdstap

Nu moeten we alle functies op de juiste manier combineren om de simulatie een tijdstap te laten maken:

```python editable=true slideshow={"slide_type": ""} tags=["NB2_init"]
def take_time_step(particles):
    for p in particles:
        p.update_position()
        
    handle_collisions(particles)
    handle_walls(particles)  

```

### Uitvoeren simulatie en tonen resultaat

Zoals aangegeven, kunnen we een animatie maken van de positie en snelheid als functie van de tijd, maar we kunnen ook het eindresultaat tonen en interpreteren:

```python
particles = []
create_particles(particles)
for i in range(100):
    take_time_step(particles)

plt.figure()
plt.xlabel('x')
plt.ylabel('y')
plt.gca().set_aspect('equal')
plt.xlim(-BOX_SIZE_0/2, BOX_SIZE_0/2)
plt.ylim(-BOX_SIZE_0/2, BOX_SIZE_0/2)

for p in particles:
    plt.plot(p.r[0], p.r[1], 'k.', ms=25)
    plt.arrow(p.r[0], p.r[1], p.v[0], p.v[1], 
              head_width=0.05, head_length=0.1, color='red')
plt.show()
```

### Toevoegen animatie

Zoals gezegd: het kost veel meer rekenkracht om een animatie te maken over de tijd. Soms kan het wel helpen om te zien of de simulatie aan alle verwachtingen voldoet. 

```python
from matplotlib.animation import FuncAnimation
from IPython.display import HTML

fig, ax = plt.subplots()
ax.set_xlabel('x')
ax.set_ylabel('y')
ax.set_xlim(-BOX_SIZE_0/2, BOX_SIZE_0/2)
ax.set_ylim(-BOX_SIZE_0/2, BOX_SIZE_0/2)
ax.set_aspect('equal')
dot, = ax.plot([], [], 'ro', ms=13);

def init():
    dot.set_data([], [])
    return dot,

def update(frame):
    take_time_step(particles)
    dot.set_data([p.r[0] for p in particles], [p.r[1] for p in particles])
    return dot,

ani = FuncAnimation(fig, update, frames=100, init_func=init, blit=True, interval=50)
HTML(ani.to_jshtml())
```

### Controle code

Om te controleren of onze code werkt passen we nu de code aan.

```{exercise}
:label: ex-recap-7
Voeg aan de simulatie een regel toe die voor elke tijdstap bepaalt wat de totale kinetische energie is voor alle deeltjes en neem deze waarde op in een array die bij elke tijdstap met één element groeit in lengte. Maak vervolgens een plot van de totale kinetische energie als functie van de tijd gedurende een simulatie van 100 tijdstappen.
```

```python
# plotten van kinetische energie als functie van tijd
particles = []
energy_tot = []
create_particles(particles)

for i in range(100):
    take_time_step(particles)

    # Tel de bewegingsenergie van alle deeltjes op
    totale_energie = sum(p.kin_energy for p in particles)
    energy_tot.append(totale_energie)

# De eerste opgeslagen energie hoort bij tijd DT
tijd = np.arange(1, 101) * DT

plt.figure()
plt.plot(tijd, energy_tot)
plt.xlabel("Tijd (simulatie-eenheid)")
plt.ylabel("Totale kinetische energie (simulatie-eenheid)")
plt.title("Controle van energiebehoud")
plt.grid()
plt.show()
```

```{exercise} 
De totale kinetische energie blijft vrijwel constant. De kleine verschillen worden veroorzaakt door afronding bij berekeningen met kommagetallen. De code hieronder drukt de absolute en relatieve spreiding van deze run af. De ingezoomde grafiek toont de schaal; er is geen fysiek energieverlies in dit krachtenvrije model met elastische botsingen.
```

```{solution} ex-recap-8
De totale kinetische energie blijft vrijwel constant. De zeer kleine variaties ontstaan door afrondingsfouten bij berekeningen met kommagetallen in Python. Het gaat dus om numerieke onnauwkeurigheid, niet om fysiek energieverlies. De variaties liggen doorgaans rond \(10^{-14}\) tot \(10^{-13}\) in de gebruikte simulatie-eenheden.
```
```python
# Opdracht 8: bepaal de schaal uit de eigen simulatie.
energie = np.asarray(energy_tot)
print(f'Energiespreiding: {np.ptp(energie):.3e}')
print(f'Relatieve spreiding: {np.ptp(energie) / abs(energie[0]):.3e}')
plt.figure()
plt.plot(tijd, energie - energie[0])
plt.xlabel('Tijd (simulatie-eenheid)')
plt.ylabel('Energie minus eerste opgeslagen energie')
plt.ticklabel_format(axis='y', style='sci', scilimits=(0, 0))
plt.grid()
plt.show()
```

Voor simulaties waarbij de kans op botsingen heel groot is (richting vloeistof), is er een handige methode om de snelheid van je simulatie op te voeren.
In onderstaande code wordt daar een voorbeeld van gegeven.

```{code} python
def handle_collisions(particles):
    ignore_list = []
    for i, p1 in enumerate(particles):
        if p1 in ignore_list:
            continue
        for j, p2 in enumerate(particles):
            if p1 is p2:
                continue                
            if collide_detection(particles[i], particles[j]):
                particle_collision(particles[i], particles[j])
                ignore_list.append(p2)
```

```{exercise} Controleren van beperkingen 🌶 
:label: ex-recap-10

Leg uit wat deze code precies doet. 

Maak een script waarbij twee deeltjes met dezelfde (absolute) snelheid op een derde deeltje afbewegen en tegelijk zouden botsen.
- Laat zien dat 'slechts' twee deeltjes een interactie met elkaar aan gaan.
- Leg uit waarom dat een acceptabele benadering is wanneer je veel deeltjes botsingen per tijdseenheid hebt.
- Voor wie een uitdaging wil: maak een grafiek met het aantal botsingen per tijdseenheid. Dit om bovenstaande benadering verder te verantwoorden.
```



```{solution} ex-recap-10
De buitenste lus kiest een deeltje en de binnenste lus controleert de mogelijke
partners. Zelfparen worden overgeslagen. Na een botsing komt de tweede partner
in `ignore_list` en wordt die later in de buitenste lus overgeslagen.

De gegeven code controleert deze lijst echter niet in de binnenste lus.
Daardoor kan een deeltje toch bij meerdere botsingen in dezelfde tijdstap
betrokken raken. Het eerste experiment hieronder laat dat zien.

Voor de bedoelde beperking moet je beide partners als gebruikt markeren en
na een botsing stoppen met partners zoeken. De tweede test laat zien dat dan
slechts twee van de drie deeltjes een interactie hebben. Deze beperking is
een benadering: een kleine tijdstap en een geringe invloed van meervoudige
contacten zijn nodig. Een hoge botsingsfrequentie alleen is geen garantie.
```

```python
# Opdracht 9: vergelijk de gegeven code met de bedoelde beperking.
def maak_drie_deeltjes():
    afstand = 2 * RADIUS + 0.5 * V_0 * DT
    return [
        ParticleClass(1, [V_0, 0], [-afstand, 0], RADIUS),
        ParticleClass(1, [0, 0], [0, 0], RADIUS),
        ParticleClass(1, [-V_0, 0], [afstand, 0], RADIUS)
    ]

def test_gegeven_code(deeltjes):
    ignore_list = []
    paren = []
    for i, p1 in enumerate(deeltjes):
        if p1 in ignore_list:
            continue
        for j, p2 in enumerate(deeltjes):
            if p1 is p2:
                continue
            if collide_detection(p1, p2):
                particle_collision(p1, p2)
                ignore_list.append(p2)
                paren.append((i, j))
    return paren

def test_een_botsing_per_deeltje(deeltjes):
    gebruikt = []
    paren = []
    for i in range(len(deeltjes)):
        if i in gebruikt:
            continue
        for j in range(i + 1, len(deeltjes)):
            if j in gebruikt:
                continue
            if collide_detection(deeltjes[i], deeltjes[j]):
                particle_collision(deeltjes[i], deeltjes[j])
                gebruikt.extend([i, j])
                paren.append((i, j))
                break
    return paren

for naam, methode in [('Gegeven code', test_gegeven_code),
                       ('Beperkt tot één botsing', test_een_botsing_per_deeltje)]:
    proef = maak_drie_deeltjes()
    for p in proef:
        p.update_position()
    paren = methode(proef)
    betrokken = []
    for i, j in paren:
        if i not in betrokken:
            betrokken.append(i)
        if j not in betrokken:
            betrokken.append(j)
    print(naam, ': paren', paren,
          '; aantal betrokken deeltjes:', len(betrokken))
```

````{tip} Nog sneller
Er is een manier om je script nog sneller te maken. 
Die methode gaat wel voorbij aan wat we verwachten van eerstejaars, maar het idee is de moeite waard om te bekijken.
Bij $N$ deeltjes zou je $\frac{N(N-1)}{2}$ mogelijke botsingen moeten bekijken. 
Door gebruik te maken van een ignore list maak je die mogelijk aantal botsingen al een stuk minder.
Maar je zou ook er van uit kunnen gaan dat botsingen slechts plaats vinden met deeltjes die in de buurt zijn.
Als je een grid maakt en elk deeltje in een grid zet, hoeft elk deeltje slechts in de naastgelegen velden te "kijken" of daar een deeltje aanwezig is waarmee een botsing kan plaats vinden.

In onderstaande figuur is dat weergegeven. 
Het lichtrode deeltje heeft potentieel maar negen mogelijke botsingen. 
Dat script kan verder geoptimaliseerd worden door van links naar rechts per grid te lopen, dan hoeven zelfs niet alle velden bekeken te worden.

```{figure} ../figures/grid.png
:width: 50%
```

````


In de volgende notebooks maken we veelal gebruik van numpy functies.
In sommige gevallen is dat sneller, maar lang niet altijd.
Het is good-practice om na te gaan wat sneller is.
Aan de andere kant moet de tekst ook leesbaar blijven...

Als onderdeel om excellent te scoren verwachten we dat je een aantal checks tussendoor doet om code sneller te maken.
In onderstaande testcode, gemaakt door Josh Sleijfer wordt een van die functies getest.
Wat blijkt?
Voor "kleine" vectoren is het sneller om geen gebruik te maken van Numpy maar voor grotere vectoren wel!

```{code} python
import numpy as np
import time

L = 2                # lengte van de vector
repeats = 1_000_000  # aantal herhalingen

rnd_vec1 = np.random.rand(L, repeats)
 
# test numpy dot product
t0 = time.perf_counter()
for vec1 in rnd_vec1.T:
    dot = np.dot(vec1, vec1)
t1 = time.perf_counter()

print(f"Numpy: Time taken for {repeats} dot products of length {L}: {t1 - t0:.4f} seconds")

# test no numpy dot product 
t0 = time.perf_counter()
for vec1 in rnd_vec1.T:
    dot = vec1[0] * vec1[0] + vec1[1] * vec1[1] # + vec1[2] * vec1[2] + vec1[3] * vec1[3] # don't forget to adjust!
t1 = time.perf_counter()

print(f"No Numpy: Time taken for {repeats} dot products of length {L}: {t1 - t0:.4f} seconds")

# test fully vectorized 
t0 = time.perf_counter()
dot = np.sum(rnd_vec1[0] * rnd_vec1[0] + rnd_vec1[1] * rnd_vec1[1])
t1 = time.perf_counter()
print(f"Fully vectorized: Time taken for {repeats} dot products of length {L}: {t1 - t0:.4f} seconds")

```



### 


### 


## Brownian motion

Een van de bekendste voorbeelden van botsende deeltjes in de natuur is Brownian motion.
Fijn gemalen pollen in water lijken te dansen in willekeurige richting.
Dit komt doordat de pollen worden geraakt door watermoleculen die in alle richtingen bewegen.
Omdat de pollen veel zwaarder zijn dan watermoleculen, dus de beweging van de pollen is veel langzamer en minder "intens" dan die van de watermoleculen.
Dit proces van willekeurige beweging door botsingen met kleinere deeltjes wordt Brownian motion genoemd en kunnen we simuleren op basis van ons (premature) botsingsmodel.
Daarbij kunnen we ook gebruik maken van de zojuist geleerde manier van tracking van deeltjes, waarbij we een zowel het zware bolletjes als een enkel deeltje kunnen volgen.

Let op!
We bestuderen hier nog geen thermische effecten, deze opdrachten zijn met name bedoeld om beter te begrijpen hoe het botsingsmodel in elkaar zit.

Voor een theoretische achtergrond over Brownian motion, verwijzen we naar de [Feynman lectures on Physics](https://www.feynmanlectures.caltech.edu/I_41.html).

```{warning}
In dit notebook zitten delen waar ruimte is om code toe te voegen, maar waarbij je denkt... waarom dan?
In een latere opdracht moet je terug naar die cell en de juiste code toevoegen.
```

```python
import numpy as np
import matplotlib.pyplot as plt
```

```python tags=["NB2_init"]
# Maken van de ParticleClass

class ParticleClass:
    # Het maken van het deeltje
    def __init__(self, m, v, r, R, c):
        self.m = m                         
        self.v = np.array(v, dtype=float)  
        self.r = np.array(r, dtype=float)  
        self.R = R  
        self.c = c

    # Het updaten van de positie, eventueel met zwaartekracht
    def update_position(self):
        self.r += self.v * dt #+ 1/2 * a * dt**2  
              
    # Harde wand
    def boxcollision(self):
        if abs(self.r[0]) + self.R > Box_length: 
            self.v[0] = -self.v[0]                                  # Omdraaien van de snelheid
            self.r[0] = np.sign(self.r[0]) * (Box_length - self.R)  # Zet terug net binnen box                 
        if abs(self.r[1]) + self.R > Box_length: 
            self.v[1] = -self.v[1]     
            self.r[1] = np.sign(self.r[1]) * (Box_length - self.R) 
            
    @property
    def momentum(self):
        return self.m * self.v
    
    @property
    def kin_energy(self):
        return 1/2 * self.m * np.dot(self.v, self.v)
```

```python tags=["NB2_init"]
# Aanmaken van de randvoorwaarden en initiele condities
Box_size_0 = 10
Box_length_0 = Box_size_0/2
Box_length = Box_length_0     # De grootte van de box kan wijzigen!

# Particles
particles = []
N = 40
v_0 = 1

dt = 0.04

# Aanmaken van deeltjes
for i in range(N-1):
    vx = np.random.uniform(-v_0,v_0)
    vy = np.random.choice([-1, 1])*np.sqrt(v_0**2-vx**2)        
    pos = np.random.uniform(-Box_length + 0.5, Box_length - 0.5, 2)
    particles.append(ParticleClass(m=1.0, v=[vx, vy], r = pos, R=.5,c='blue')) 

# Zwaar deeltje: massa 20, stilstaand in het midden, straal 0.5, rood.
particles.append(ParticleClass(m=20.0, v=[0, 0], r = [0, 0], R=.5,c='red')) 

```

```{exercise} Brownian motion
:label: ex-brownian-1

Leg uit wat er in de laatste regel van bovenstaande script gebeurt.
Voeg voor deze regel goede metadata toe.
```

```{solution} ex-brownian-1
De laatste regel maakt één zwaar deeltje aan en voegt dit toe aan de lijst `particles`. Het heeft massa 20 en is daarmee twintig keer zo zwaar als een licht deeltje. Het begint stilstaand op positie [0, 0], heeft straal 0,5 en wordt rood weergegeven. Samen met de 39 lichte deeltjes bevat de simulatie zo 40 deeltjes.
```

Er is een doos vol met deeltjes op willekeurige positie aangemaakt.
We willen kijken waar de deeltjes zijn terechtgekomen.
Hieronder staat dit weergegeven. 



```python
# Inspecteren van beginsituatie
plt.figure()

plt.xlabel('x')
plt.ylabel('y')

plt.xlim(-Box_length_0,Box_length_0)
plt.ylim(-Box_length_0,Box_length_0)


for particle, particle_object in enumerate(particles):
    plt.plot(particle_object.r[0],particle_object.r[1],color=particle_object.c,marker='.')
    plt.arrow(particle_object.r[0],particle_object.r[1], 
                particle_object.v[0],particle_object.v[1], 
                head_width=0.05, head_length=0.1, color='red')
plt.show()

```

```{exercise} 
:label: ex-brownian-2

Er staat ook code met comments ervoor, wat doet deze code? 
Check je antwoord door de comments weg te halen.
Hoe wordt er voor gezorgd dat de snelheid van elk deeltje gelijk is?
```

```{solution} ex-brownian-2
De uitgecommentarieerde `plt.arrow`-code tekent bij elk deeltje een pijl die zijn snelheid weergeeft. De richting van de pijl geeft de bewegingsrichting aan en de lengte geeft de snelheidsgrootte aan.

De lichte deeltjes hebben dezelfde beginsnelheidsgrootte, doordat de verticale component wordt gekozen als:

$$
v_y=\pm\sqrt{v_0^2-v_x^2}.
$$

Hierdoor geldt:

$$
|\vec v|=\sqrt{v_x^2+v_y^2}=v_0.
$$

De richtingen kunnen wel verschillen. Het zware deeltje is een uitzondering: dat begint stilstaand.
```
We gaan nu de functies van de simulatie weer aanroepen:

```python
# Het bepalen of er een botsing plaats vindt
def collide_detection(self, other):
    dx = self.r[0] - other.r[0]
    dy = self.r[1] - other.r[1]
    rr = self.R + other.R
    return  dx**2+dy**2 < rr**2 
        
def particle_collision(p1: ParticleClass, p2: ParticleClass):
    """ past snelheden aan uitgaande van overlap """
    m1, m2 = p1.m, p2.m
    delta_r = p1.r - p2.r
    delta_v = p1.v - p2.v
    dot_product = np.dot(delta_r, delta_v)
    
    # Als deeltjes van elkaar weg bewegen dan geen botsing
    if dot_product >= 0: # '='-teken voorkomt ook problemen als delta_r == \vec{0}
        return
    
    distance_squared = np.dot(delta_r, delta_r) 
    # Botsing oplossen volgens elastische botsing in 2D
    p1.v -= 2 * m2 / (m1 + m2) * dot_product / distance_squared * delta_r
    p2.v += 2 * m1 / (m1 + m2) * dot_product / distance_squared * delta_r

def handle_collisions(particles):
    counter = 0
    for i in range(len(particles)):
        for j in range(i + 1, len(particles)):
            p1 = particles[i]
            p2 = particles[j]
            if collide_detection(p1, p2):
                delta_r = p1.r - p2.r
                delta_v = p1.v - p2.v
                if np.dot(delta_r, delta_v) < 0:
                    particle_collision(p1, p2)
                    counter += 1
    return counter
```

In onderstaande code geven we de code voor de simulatie en volgen we de positie van het zware deeltje. 

```python
# Volg het zware deeltje en één licht deeltje
zwaar = particles[-1]
licht = particles[0]

# Bewaar ook de beginposities
pad_zwaar = [zwaar.r.copy()]
pad_licht = [licht.r.copy()]

botsingen = []

# Voer 400 tijdstappen uit
for i in range(400):
    for p in particles:
        p.update_position()
        p.boxcollision()

    botsingen.append(handle_collisions(particles))

    pad_zwaar.append(zwaar.r.copy())
    pad_licht.append(licht.r.copy())

# Zet de opgeslagen posities om naar arrays
pad_zwaar = np.array(pad_zwaar)
pad_licht = np.array(pad_licht)

# Teken beide trajecten
fig, ax = plt.subplots(figsize=(7, 7))

ax.plot(
    pad_zwaar[:, 0], pad_zwaar[:, 1],
    color="red", label="Zwaar deeltje"
)
ax.plot(
    pad_licht[:, 0], pad_licht[:, 1],
    color="blue", label="Licht deeltje"
)

# Beginposities: rondjes; eindposities: kruisjes
ax.scatter(
    [pad_zwaar[0, 0], pad_licht[0, 0]],
    [pad_zwaar[0, 1], pad_licht[0, 1]],
    c=["red", "blue"], marker="o", label="Beginposities"
)
ax.scatter(
    [pad_zwaar[-1, 0], pad_licht[-1, 0]],
    [pad_zwaar[-1, 1], pad_licht[-1, 1]],
    c=["red", "blue"], marker="x", label="Eindposities"
)

ax.set_xlim(-Box_length, Box_length)
ax.set_ylim(-Box_length, Box_length)
ax.set_aspect("equal")
ax.set_xlabel("x (simulatie-eenheid)")
ax.set_ylabel("y (simulatie-eenheid)")
ax.set_title("Beweging van een zwaar en een licht deeltje")
ax.legend()
ax.grid()
plt.show()
```

```{exercise} Brownian motion in beeld
:label: ex-brownian-3
- Draai de simulatie een keer en bestudeer de output.
- Voeg zelf een tweede tracking toe van een licht deeltje en verbeter de plot.
- Wat zijn overeenkomsten en verschillen tussen de beweging van de twee deeltjes?
- Wat valt je op als je de simulatie een aantal keer runt?
```

```{solution} ex-brownian-3
Beide deeltjes bewegen rechtlijnig tussen botsingen. Bij botsingen kunnen hun snelheid en bewegingsrichting veranderen, waardoor geknikte trajecten ontstaan.

Het zware deeltje begint stilstaand en komt door botsingen met lichte deeltjes in beweging. Door zijn grotere massa verandert zijn snelheid bij een vergelijkbare botsing minder sterk. Het lichte deeltje beweegt doorgaans sneller en legt daardoor vaak een langer traject af.

Bij nieuwe willekeurige beginposities en snelheidsrichtingen ontstaan andere trajecten. Het algemene gedrag blijft vergelijkbaar: het zware deeltje wordt door botsingen met de lichte deeltjes heen en weer bewogen. Dit model bootst zo Brownse beweging na.
```
We zouden gevoel willen krijgen voor het aantal botsingen dat per tijdseenheid plaatsvindt. 
Elke keer dat er een botsing plaatsvindt, zou de counter met 1 omhoog moeten gaan.
Idealiter wordt het aantal botsingen opgeslagen in een array zodat je het aantal botsingen als functie van de tijd kunt weergeven.

```{exercise}
Pas bovenstaand idee toe in de eerder gemaakte code.
Plot hieronder het aantal botsingen als functie van de tijd.
```

```python
# Opdracht 13: de aantallen zijn in de trackinglus opgeslagen.
tijd_botsingen = np.arange(1, len(botsingen) + 1) * dt
plt.figure(figsize=(9, 4))
plt.plot(tijd_botsingen, botsingen)
plt.xlabel('Tijd (simulatie-eenheid)')
plt.ylabel('Aantal deeltjesbotsingen per tijdstap')
plt.title('Botsingen tijdens de simulatie')
plt.grid()
plt.show()
```

```{warning} 🌶 Let op!
:icon: false
De onderstaande opdrachten vallen buiten de stof maar tellen mee als je excellent wilt behalen.
```

In zulke fysica modellen is de afgelegde weg (afstand tussen begin en eindpunt) van belang.
Deze afgelegde weg zegt iets over de snelheid van difussie.
Idealiter bekijken we een histogram.
Maar voor een histogram hebben we veel deeltjes nodig.



```{exercise} Afgelegde weg 🌶
:label: ex-brownian-4

- Maak een simulatie met 361 deeltjes, waarvan 1 zwaar deeltje.
- Houd rekening met de boxgrootte, deze moet mee schalen!
- Maak een histogram van de afgelegde weg voor alle deeltjes. 
- Geef de afgelegde weg van het grote deeltje duidelijk aan.
```



En nu vergelijken we twee massagroepen met zwaartekracht.

```{exercise} Onderzoek dit vermoeden 🌶
- maak de doos 2x zo hoog als breed;
- verdubbel het totale aantal deeltjes;
- zet een artificieel grote zwaartekracht aan.
```




```python

```
