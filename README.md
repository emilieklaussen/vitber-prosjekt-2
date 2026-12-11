# Tilfeldig vandring og diffusjon

Gruppeprosjekt (tre studenter) i TMA4320 Introduksjon til vitenskapelige beregninger ved NTNU, våren 2026.

## Innhold

Prosjektet kobler diffusjonslikningen til en diskret modell der partikler hopper til venstre, til høyre eller blir stående, styrt av et potensial V(x).

- Viser analytisk at et uttrykk med en gaussisk kjerne løser diffusjonslikningen
- Utleder hoppesannsynligheter med Boltzmann-vekting og diskuterer grensetilfellene høy og lav temperatur
- Monte Carlo-simulering av 101 partikler over 200 steg, med gjennomsnitt over 100 kjøringer
- Sammenligner konstant og lineært potensial: konstant potensial gir en tilnærmet gaussisk fordeling, mens et lineært potensial forskyver fordelingen

## Verktøy

Python og Jupyter Notebook. Koden ligger i prosjekt2.ipynb.
