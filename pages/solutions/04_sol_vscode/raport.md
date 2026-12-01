# Rzut ukośny bez oporu i z oporem powietrza

*Raport obliczeniowy: od równań Newtona do symulacji numerycznej.*

**Temat:** ruch ciała wyrzuconego pod kątem do poziomu.  
**Metoda:** wyprowadzenie analityczne, modelowanie oporu i symulacja w Pythonie.  
**Charakter wyników:** obliczenia modelowe, nie pomiary laboratoryjne.

Rzut ukośny można rozłożyć na dwa ruchy: jednostajny w poziomie i jednostajnie zmienny w pionie. To rozdzielenie działa dokładnie, dopóki pomijamy opór powietrza. Gdy opór uwzględnimy, składowe ruchu sprzęgają się przez wartość całkowitej prędkości i rozwiązanie trzeba wyznaczyć numerycznie.

W raporcie prędkość początkowa i kąt odpowiadają podanym cyfrom indeksu: $v_0=36\,\mathrm{m/s}$ oraz $\alpha=7^\circ=0{,}1222\,\mathrm{rad}$. Kąt podajemy równolegle w stopniach dla czytelności i w radianach w równaniach oraz obliczeniach.

## Spis treści

1. [Model bez oporu](#1-model-bez-oporu)
2. [Wyprowadzenie równań bez oporu](#2-wyprowadzenie-równań-bez-oporu)
3. [Wykresy bez oporu](#3-wykresy-bez-oporu)
4. [Model z oporem powietrza](#4-model-z-oporem-powietrza)
5. [Równania ruchu z oporem](#5-równania-ruchu-z-oporem)
6. [Wykresy z oporem](#6-wykresy-z-oporem)
7. [Porównanie i wnioski](#7-porównanie-i-wnioski)
8. [Kod i odtwarzanie wyników](#8-kod-i-odtwarzanie-wyników)

---

## 1. Model bez oporu

Przyjmujemy układ współrzędnych z początkiem w miejscu wyrzutu, osią $x$ skierowaną poziomo, a osią $y$ pionowo w górę. Ciało startuje z poziomu $y_0=0$ z prędkością początkową $v_0$ pod kątem $\alpha$.

Zakładamy, że:

- przyspieszenie grawitacyjne jest stałe i wynosi $g=9{,}81\,\mathrm{m/s^2}$,
- pomijamy opór powietrza, obrót ciała i zmianę jego masy,
- Ziemię traktujemy jako płaską w skali zasięgu, a ruch rozpatrujemy blisko jej powierzchni,
- ciało ląduje na tej samej wysokości, z której zostało wyrzucone.

![Schemat rzutu ukośnego: wektor prędkości początkowej rozłożony na składowe poziomą i pionową oraz przyspieszenie grawitacyjne skierowane w dół](files/rzut_schemat.svg)

*Rysunek 1.* Schemat modelu. Składowa $v_{0x}$ jest stała, natomiast $v_y$ zmienia się pod wpływem grawitacji.

### Wielkości i parametry

| Symbol | Znaczenie | Wartość lub jednostka SI |
| :--- | :--- | :---: |
| $v_0$ | wartość prędkości początkowej | $36\,\mathrm{m/s}$ |
| $\alpha$ | kąt wyrzutu | $0{,}1222\,\mathrm{rad}$ ($7^\circ$) |
| $g$ | przyspieszenie grawitacyjne | $9{,}81\,\mathrm{m/s^2}$ |
| $x,y$ | współrzędne położenia | $\mathrm{m}$ |
| $v_x,v_y$ | składowe prędkości | $\mathrm{m/s}$ |
| $t$ | czas | $\mathrm{s}$ |

Początkowe składowe prędkości to:

$$
v_{0x}=v_0\cos\alpha=35{,}73\,\mathrm{m/s},\qquad
v_{0y}=v_0\sin\alpha=4{,}39\,\mathrm{m/s}.
$$

## 2. Wyprowadzenie równań bez oporu

Na ciało działa tylko siła ciężkości $\vec F_g=m\vec g$. Z drugiej zasady Newtona w obu osiach:

$$
m\ddot{x}=0,\qquad m\ddot{y}=-mg,
$$

czyli:

$$
\ddot{x}=0,\qquad \ddot{y}=-g.
$$

Całkujemy równania po czasie, korzystając z warunków początkowych $x(0)=0$, $y(0)=0$, $v_x(0)=v_0\cos\alpha$ i $v_y(0)=v_0\sin\alpha$:

$$
v_x(t)=v_0\cos\alpha,\qquad
v_y(t)=v_0\sin\alpha-gt,
$$

$$
x(t)=v_0\cos\alpha\,t,\qquad
y(t)=v_0\sin\alpha\,t-\frac{gt^2}{2}.
$$

### Trajektoria, czas lotu i zasięg

Z równania poziomego $t=x/(v_0\cos\alpha)$. Podstawienie do równania pionowego eliminuje czas:

$$
y(x)=x\tan\alpha-\frac{g x^2}{2v_0^2\cos^2\alpha}.
$$

W najwyższym punkcie $v_y=0$. Stąd:

$$
t_{\mathrm{wzn}}=\frac{v_0\sin\alpha}{g},\qquad
h_{\max}=\frac{v_0^2\sin^2\alpha}{2g}.
$$

Warunek powrotu do poziomu wyrzutu ma postać $y(t)=0$. Poza rozwiązaniem $t=0$ otrzymujemy czas lotu i zasięg:

$$
t_{\mathrm{lot}}=\frac{2v_0\sin\alpha}{g},\qquad
R=v_0\cos\alpha\,t_{\mathrm{lot}}
=\frac{v_0^2\sin(2\alpha)}{g}.
$$

Dla ustalonego $v_0$ zasięg idealny jest największy przy $\alpha=45^\circ$. Wynik ten zależy od założenia o jednakowej wysokości startu i lądowania oraz od pominięcia oporu.

### Wyniki modelu idealnego

| Wielkość | Wynik |
| :--- | ---: |
| Składowa początkowa $v_{0x}$ | $35{,}73\,\mathrm{m/s}$ |
| Składowa początkowa $v_{0y}$ | $4{,}39\,\mathrm{m/s}$ |
| Czas wznoszenia | $0{,}447\,\mathrm{s}$ |
| Czas lotu | $0{,}894\,\mathrm{s}$ |
| Maksymalna wysokość | $0{,}981\,\mathrm{m}$ |
| Zasięg | $31{,}96\,\mathrm{m}$ |

## 3. Wykresy bez oporu

Tor jest parabolą. Wznoszenie i opadanie są symetryczne względem chwili osiągnięcia maksymalnej wysokości: na tej samej wysokości ciało ma prędkości pionowe o jednakowej wartości i przeciwnych zwrotach.

![Porównanie toru idealnego i toru z oporem powietrza dla v0 równego 36 m/s oraz kąta 7 stopni](files/tor_lotu.svg)

*Rysunek 2.* Parabola bez oporu oraz krótszy i niższy tor z oporem. Wykres pokazuje oba modele dla tej samej prędkości początkowej.

![Położenie poziome i pionowe w czasie dla modelu bez oporu i modelu z oporem](files/polozenie_czas.svg)

*Rysunek 3.* Bez oporu $x(t)$ rośnie liniowo. W modelu z oporem maleje składowa pozioma prędkości, a zatem wykres $x(t)$ stopniowo się spłaszcza.

![Składowe prędkości w funkcji czasu w modelu bez oporu i z oporem](files/predkosc_czas.svg)

*Rysunek 4.* W modelu idealnym $v_x$ jest stałe, a $v_y$ maleje liniowo. Opór zmienia obie składowe prędkości.

W pierwszej części skryptu analityczne równania zapisujemy bezpośrednio:

```python
angle = np.deg2rad(ALPHA_DEG)
flight_time = 2 * V0 * np.sin(angle) / G
time = np.linspace(0.0, flight_time, 1000)
x = V0 * np.cos(angle) * time
y = V0 * np.sin(angle) * time - 0.5 * G * time**2
vx = np.full_like(time, V0 * np.cos(angle))
vy = V0 * np.sin(angle) - G * time
```

## 4. Model z oporem powietrza

Siła oporu ma zwrot przeciwny do prędkości. W tym raporcie pokazujemy dwa przybliżenia:

1. **Opór liniowy** $\vec F_D=-b\vec v$ jest prostym modelem dydaktycznym. Sprawdza się dla małych prędkości i małych liczb Reynoldsa; jego równania mają rozwiązanie analityczne.
2. **Opór kwadratowy** $\vec F_D=-c|\vec v|\vec v$ lepiej opisuje opływ kuli przy dużej prędkości. To ten model wykorzystujemy do obliczeń liczbowych i wykresów porównawczych.

Dla kuli współczynnik w modelu kwadratowym wynika z gęstości powietrza, współczynnika oporu i pola przekroju:

$$
c=\frac{1}{2}\rho C_D A,\qquad A=\pi r^2.
$$

Przyjmujemy modelową piłkę o masie $m=0{,}145\,\mathrm{kg}$ i promieniu $r=0{,}0366\,\mathrm{m}$, gęstość powietrza $\rho=1{,}225\,\mathrm{kg/m^3}$ oraz współczynnik oporu kuli $C_D=0{,}47$. Są to przybliżone parametry; rzeczywisty $C_D$ zależy m.in. od prędkości, chropowatości i rotacji. Dla tych wartości $A=0{,}004207\,\mathrm{m^2}$ i $c=0{,}001211\,\mathrm{kg/m}$.

![Schemat sił podczas ruchu w powietrzu: ciężar skierowany w dół oraz opór skierowany przeciwnie do wektora prędkości](files/opory_schemat.svg)

*Rysunek 5.* Opór nie jest skierowany wyłącznie w dół: jego kierunek jest przeciwny do chwilowej prędkości.

## 5. Równania ruchu z oporem

### Opór liniowy

Dla $\vec F_D=-b\vec v$ druga zasada Newtona daje:

$$
m\dot{v}_x=-bv_x,\qquad m\dot{v}_y=-mg-bv_y.
$$

Wprowadzamy $\lambda=b/m$, o jednostce $\mathrm{s^{-1}}$. Rozdzielenie zmiennych w równaniu poziomym prowadzi do $v_x(t)=v_{0x}e^{-\lambda t}$. W pionie rozwiązujemy równanie liniowe $\dot{v}_y+\lambda v_y=-g$, mnożąc je przez czynnik całkujący $e^{\lambda t}$:

$$
\frac{d}{dt}\left(e^{\lambda t}v_y\right)=-ge^{\lambda t}.
$$

Po całkowaniu i użyciu warunku $v_y(0)=v_{0y}$ dostajemy:

$$
v_x(t)=v_{0x}e^{-\lambda t},\qquad
v_y(t)=\left(v_{0y}+\frac{g}{\lambda}\right)e^{-\lambda t}-\frac{g}{\lambda}.
$$

Kolejne całkowanie daje położenie:

$$
x(t)=x_0+\frac{v_{0x}}{\lambda}\left(1-e^{-\lambda t}\right),
$$

$$
y(t)=y_0+\frac{v_{0y}+g/\lambda}{\lambda}\left(1-e^{-\lambda t}\right)-\frac{g}{\lambda}t.
$$

Chwilę lądowania wyznacza równanie $y(t)=0$, które na ogół rozwiązujemy numerycznie.

### Opór kwadratowy użyty w symulacji

Dla $\vec F_D=-c|\vec v|\vec v$ i $|\vec v|=\sqrt{v_x^2+v_y^2}$ równania pierwszego rzędu są następujące:

$$
\dot{x}=v_x,\qquad \dot{y}=v_y,
$$

$$
\dot{v}_x=-\frac{c}{m}\sqrt{v_x^2+v_y^2}\,v_x,
$$

$$
\dot{v}_y=-g-\frac{c}{m}\sqrt{v_x^2+v_y^2}\,v_y.
$$

Widać sprzężenie osi: opór poziomy zależy również od składowej pionowej, ponieważ zależy od całkowitej szybkości. Nie ma tu prostego wzoru na tor; układ całkujemy numerycznie, aż ciało ponownie osiągnie $y=0$.

![Schemat sił i wektorów w rzucie ukośnym z oporem powietrza](files/opory_schemat.svg)

*Rysunek 6.* Przy wznoszeniu opór ma składową poziomą przeciwną do $v_x$ oraz pionową przeciwną do $v_y$; po minięciu wierzchołka zmienia zwrot składowej pionowej.

## 6. Wykresy z oporem

Układ równań kwadratowego oporu rozwiązujemy metodą adaptacyjnego całkowania. Przykładowa funkcja prawej strony oraz warunek kończący obliczenia w chwili lądowania:

```python
def equations(_time, state):
    _x, _y, vx, vy = state
    speed = np.hypot(vx, vy)
    return [
        vx,
        vy,
        -(DRAG_FACTOR / MASS) * speed * vx,
        -G - (DRAG_FACTOR / MASS) * speed * vy,
    ]

def touchdown(_time, state):
    return state[1]

touchdown.terminal = True
touchdown.direction = -1
solution = solve_ivp(
    equations, (0.0, 30.0), initial_state,
    events=touchdown, rtol=1e-9, atol=1e-11,
)
```

Energia pokazuje, że opór nie jest jedynie zmianą kształtu toru: odbiera energię mechaniczną. Moc siły oporu wynosi:

$$
P_D=\vec F_D\cdot\vec v=-c|\vec v|^3.
$$

Po dodaniu energii kinetycznej, potencjalnej i energii rozproszonej bilans powinien pozostać stały:

$$
E_k+E_p+E_{\mathrm{roz}}=\frac{1}{2}mv^2+mgy+\int_0^t c|\vec v(\tau)|^3\,d\tau=\mathrm{const}.
$$

![Energia kinetyczna, potencjalna, mechaniczna i energia rozproszona wskutek oporu](files/bilans_energii.svg)

*Rysunek 7.* Energia mechaniczna maleje, ale po uwzględnieniu energii rozproszonej całkowity bilans pozostaje prawie stały. Niewielka reszta wynika z kroku całkowania numerycznego.

## 7. Porównanie i wnioski

| Wielkość | Bez oporu | Opór kwadratowy |
| :--- | ---: | ---: |
| Czas lotu | $0{,}894\,\mathrm{s}$ | $0{,}858\,\mathrm{s}$ |
| Zasięg | $31{,}96\,\mathrm{m}$ | $27{,}28\,\mathrm{m}$ |
| Maksymalna wysokość | $0{,}981\,\mathrm{m}$ | $0{,}903\,\mathrm{m}$ |

![Zasięg w funkcji kąta wyrzutu: porównanie modelu idealnego z modelem oporu kwadratowego](files/zasieg_kat.svg)

*Rysunek 8.* Bez oporu maksimum zasięgu wypada przy $0{,}785\,\mathrm{rad}$ ($45^\circ$). Przy oporze kąt optymalny jest mniejszy; zaznaczony punkt około $0{,}707\,\mathrm{rad}$ ($40{,}5^\circ$) jest maksimum na siatce obliczeniowej co $0{,}5^\circ$.

Wyniki prowadzą do czterech wniosków:

1. Opór zmniejsza składową poziomą prędkości, więc zasięg jest krótszy niż w modelu idealnym.
2. W tym przykładzie opór skraca również czas lotu: ciało traci część pionowej prędkości wznoszenia. Nie oznacza to, że czas lotu musi być krótszy dla dowolnych parametrów i wysokości.
3. Maksymalna wysokość jest mniejsza, ponieważ opór hamuje ruch także podczas wznoszenia.
4. Przy oporze optimum zasięgu przesuwa się poniżej $45^\circ$: duży kąt wydłuża czas, przez który ciało jest hamowane.

Model ma ograniczenia. Traktuje $C_D$ i gęstość powietrza jako stałe oraz pomija wiatr, rotację i zależność oporu od stanu powierzchni. W rzeczywistym rzucie dokładność prognozy ograniczają również niepewność kąta i prędkości początkowej.

## 8. Kod i odtwarzanie wyników

Pełny kod generujący wszystkie wykresy znajduje się w [generuj_wykresy.py](generuj_wykresy.py). Korzysta z `NumPy`, `SciPy` i `Matplotlib`; uruchomienie z tego katalogu:

```powershell
python -m pip install numpy scipy matplotlib
python generuj_wykresy.py
```

Kod:

```python
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import cumulative_trapezoid, solve_ivp


OUTPUT_DIR = Path(__file__).parent / "files"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

G = 9.81
V0 = 36.0
ALPHA_DEG = 7.0
MASS = 0.145
AIR_DENSITY = 1.225
DRAG_COEFFICIENT = 0.47
BALL_RADIUS = 0.0366
AREA = np.pi * BALL_RADIUS**2
DRAG_FACTOR = 0.5 * AIR_DENSITY * DRAG_COEFFICIENT * AREA

BLUE = "#2864a5"
ORANGE = "#d47722"
GREEN = "#168578"
PURPLE = "#8455a4"
INK = "#233044"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.titlesize": 12,
    "axes.titleweight": "bold",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.alpha": 0.2,
    "lines.linewidth": 2.2,
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
})


def simulate_with_drag(speed, angle_rad, sample_count=1000):
    initial = [0.0, 0.0, speed * np.cos(angle_rad), speed * np.sin(angle_rad)]

    def equations(_time, state):
        _x, _y, vx, vy = state
        velocity = np.hypot(vx, vy)
        return [
            vx,
            vy,
            -(DRAG_FACTOR / MASS) * velocity * vx,
            -G - (DRAG_FACTOR / MASS) * velocity * vy,
        ]

    def touchdown(_time, state):
        return state[1]

    touchdown.terminal = True
    touchdown.direction = -1
    trial = solve_ivp(
        equations,
        (0.0, 30.0),
        initial,
        events=touchdown,
        dense_output=True,
        max_step=0.025,
        rtol=1e-9,
        atol=1e-11,
    )
    if not trial.success or len(trial.t_events[0]) != 1:
        raise RuntimeError("Nie udało się wyznaczyć chwili upadku.")
    times = np.linspace(0.0, trial.t_events[0][0], sample_count)
    return times, trial.sol(times)


def save_figure(figure, name):
    figure.savefig(OUTPUT_DIR / name, dpi=180, bbox_inches="tight")
    figure.savefig(OUTPUT_DIR / name.replace(".png", ".svg"), bbox_inches="tight")
    plt.close(figure)


angle = np.deg2rad(ALPHA_DEG)
flight_time_ideal = 2 * V0 * np.sin(angle) / G
time_ideal = np.linspace(0.0, flight_time_ideal, 1000)
x_ideal = V0 * np.cos(angle) * time_ideal
y_ideal = V0 * np.sin(angle) * time_ideal - 0.5 * G * time_ideal**2
vx_ideal = np.full_like(time_ideal, V0 * np.cos(angle))
vy_ideal = V0 * np.sin(angle) - G * time_ideal

time_drag, state_drag = simulate_with_drag(V0, angle)
x_drag, y_drag, vx_drag, vy_drag = state_drag
speed_drag = np.hypot(vx_drag, vy_drag)
range_ideal = x_ideal[-1]
range_drag = x_drag[-1]
max_height_ideal = np.max(y_ideal)
max_height_drag = np.max(y_drag)

figure, axis = plt.subplots(figsize=(9, 5), layout="constrained")
axis.plot(x_ideal, y_ideal, color=BLUE, label="Bez oporu powietrza")
axis.plot(x_drag, y_drag, color=ORANGE, label="Z oporem kwadratowym")
axis.scatter([0, range_ideal, range_drag], [0, 0, 0], color=[INK, BLUE, ORANGE], s=24, zorder=3)
axis.set(xlabel="Położenie poziome x [m]", ylabel="Wysokość y [m]")
axis.set_title("Tor lotu: model idealny i opór powietrza", loc="left")
axis.legend()
save_figure(figure, "tor_lotu.png")

figure, axes = plt.subplots(2, 1, figsize=(9, 6), sharex=True, layout="constrained")
axes[0].plot(time_ideal, x_ideal, color=BLUE, label="Bez oporu")
axes[0].plot(time_drag, x_drag, color=ORANGE, label="Z oporem")
axes[0].set_ylabel("x [m]")
axes[0].set_title("Współrzędne położenia w czasie", loc="left")
axes[0].legend()
axes[1].plot(time_ideal, y_ideal, color=BLUE, label="Bez oporu")
axes[1].plot(time_drag, y_drag, color=ORANGE, label="Z oporem")
axes[1].set(xlabel="Czas t [s]", ylabel="y [m]")
save_figure(figure, "polozenie_czas.png")

figure, axes = plt.subplots(2, 1, figsize=(9, 6), sharex=True, layout="constrained")
axes[0].plot(time_ideal, vx_ideal, color=BLUE, label="vx bez oporu")
axes[0].plot(time_drag, vx_drag, color=ORANGE, label="vx z oporem")
axes[0].set_ylabel("Prędkość pozioma [m/s]")
axes[0].set_title("Składowe prędkości i szybkość", loc="left")
axes[0].legend(ncol=2)
axes[1].plot(time_ideal, vy_ideal, color=GREEN, label="vy bez oporu")
axes[1].plot(time_drag, vy_drag, color=PURPLE, label="vy z oporem")
axes[1].plot(time_drag, speed_drag, color=INK, linestyle="--", label="Szybkość z oporem")
axes[1].axhline(0, color=INK, linewidth=0.8)
axes[1].set(xlabel="Czas t [s]", ylabel="Prędkość [m/s]")
axes[1].legend(ncol=2)
save_figure(figure, "predkosc_czas.png")

kinetic_energy = 0.5 * MASS * speed_drag**2
potential_energy = MASS * G * y_drag
mechanical_energy = kinetic_energy + potential_energy
dissipated_energy = cumulative_trapezoid(
    DRAG_FACTOR * speed_drag**3, time_drag, initial=0.0
)
energy_residual = mechanical_energy + dissipated_energy - mechanical_energy[0]

figure, axes = plt.subplots(2, 1, figsize=(9, 6), sharex=True, layout="constrained")
axes[0].plot(time_drag, kinetic_energy, color=BLUE, label="Energia kinetyczna")
axes[0].plot(time_drag, potential_energy, color=GREEN, label="Energia potencjalna grawitacji")
axes[0].plot(time_drag, mechanical_energy, color=ORANGE, label="Energia mechaniczna")
axes[0].set_ylabel("Energia [J]")
axes[0].set_title("Energia przy działaniu oporu powietrza", loc="left")
axes[0].legend(ncol=2)
axes[1].plot(time_drag, dissipated_energy, color=PURPLE, label="Praca utracona na opór")
axes[1].plot(time_drag, energy_residual, color=INK, linestyle="--", label="Reszta bilansu energii")
axes[1].set(xlabel="Czas t [s]", ylabel="Energia [J]")
axes[1].legend()
save_figure(figure, "bilans_energii.png")

angle_values = np.linspace(np.deg2rad(2.0), np.deg2rad(80.0), 157)
ranges_ideal = V0**2 * np.sin(2 * angle_values) / G
ranges_drag = np.array([
    simulate_with_drag(V0, value, sample_count=2)[1][0, -1]
    for value in angle_values
])
best_angle = angle_values[np.argmax(ranges_drag)]

figure, axis = plt.subplots(figsize=(9, 5), layout="constrained")
axis.plot(angle_values, ranges_ideal, color=BLUE, label="Bez oporu powietrza")
axis.plot(angle_values, ranges_drag, color=ORANGE, label="Z oporem kwadratowym")
axis.axvline(np.pi / 4, color=BLUE, linestyle=":", alpha=0.7,
             label="0,785 rad: maksimum idealne")
axis.axvline(best_angle, color=ORANGE, linestyle="--", alpha=0.7,
             label=f"{best_angle:.3f} rad: maksimum z oporem")
axis.scatter([angle], [range_drag], color=INK, zorder=3,
             label=f"Badany kąt {angle:.3f} rad")
axis.set(xlabel="Kąt wyrzutu α [rad]", ylabel="Zasięg [m]", xlim=(0, np.pi / 2))
axis.set_title("Zasięg w funkcji kąta wyrzutu", loc="left")
axis.legend(fontsize=9, ncol=2)
save_figure(figure, "zasieg_kat.png")

assert np.max(np.abs(energy_residual)) < 2e-3
assert range_drag < range_ideal
print(f"v0 = {V0:.2f} m/s; alpha = {angle:.4f} rad ({ALPHA_DEG:.2f} deg)")
print(f"Pole przekroju kuli = {AREA:.6f} m^2; czynnik oporu = {DRAG_FACTOR:.6f} kg/m")
print(f"Bez oporu: czas lotu = {flight_time_ideal:.4f} s, zasięg = {range_ideal:.4f} m, ymax = {max_height_ideal:.4f} m")
print(f"Z oporem: czas lotu = {time_drag[-1]:.4f} s, zasięg = {range_drag:.4f} m, ymax = {max_height_drag:.4f} m")
print(f"Kąt maksymalnego zasięgu z oporem = {best_angle:.4f} rad ({np.rad2deg(best_angle):.2f} deg)")
print(f"Maksymalna reszta bilansu energii = {np.max(np.abs(energy_residual)):.3e} J")
print(f"Zapisano wykresy w: {OUTPUT_DIR}")
```

Skrypt zapisuje pliki PNG i SVG w folderze `files/`. Parametry wejściowe są zebrane na początku pliku, dzięki czemu łatwo sprawdzić obliczenia lub powtórzyć symulację dla innych warunków. W tym raporcie użyto jednostek SI: metra, sekundy, kilograma, niutona i dżula; kąt w obliczeniach numerycznych jest przeliczany na radiany.

---

## Źródła i dalsza lektura

- [OpenStax: Projectile Motion](https://openstax.org/books/university-physics-volume-1/pages/4-3-projectile-motion)
- [NASA Glenn: The Drag Equation](https://www1.grc.nasa.gov/beginners-guide-to-aeronautics/drag-equation/)
- [SciPy: `solve_ivp`](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.solve_ivp.html)
