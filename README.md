# Hledání planet

Hledáme planety u cizích hvězd v datech z dalekohledu TESS (NASA).

Když planeta přejde před svou hvězdou, hvězda na pár hodin nepatrně zeslábne.
Skript `hledac_planet.py` stáhne měření jasu hvězdy a hledá v nich poklesy,
které se pravidelně opakují.

## Jak to běží

1. Do `hvezdy.txt` se zapíšou hvězdy, které chceme projít.
2. Po nahrání na GitHub se hledání spustí samo na serverech GitHubu (GitHub Actions).
3. Výsledky se uloží do složky `vysledky/`: graf pro každou hvězdu a tabulka
   `kandidati.csv`, seřazená od nejsilnějšího signálu.

## Jak číst výsledky

- **síla signálu** nad zhruba 10: stojí za bližší pohled
- **hloubka lichých a sudých přechodů** by u planety měla být stejná; když se liší,
  jde spíš o dvojici hvězd, které se navzájem zakrývají
- každý kandidát se musí porovnat se seznamem už známých planet a kandidátů (ExoFOP)
