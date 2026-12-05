# Función base del mapa logístico

Código de la monografía de Simulación (FIUBA) sobre el artículo M. F. Maritz, "A note on exact solutions of the logistic map", Chaos 30, 033136 (2020).

## Cómo correrlo

Hace falta Python 3.9 o más nuevo.

```bash
python3 -m venv .venv
source .venv/bin/activate        # en Windows: .venv\Scripts\activate
pip install -r requirements.txt
jupyter nbconvert --to notebook --execute --inplace simulaciones.ipynb
```

Esto corre el notebook completo y guarda las figuras en `figuras/`. También se puede abrir con `jupyter notebook simulaciones.ipynb` y correr todas las celdas.
