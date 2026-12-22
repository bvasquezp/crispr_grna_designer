# CRISPR-Cas9 gRNA Designer

Herramienta de línea de comandos en Python que busca ARN guía (gRNA) candidatos para CRISPR-Cas9 (SpCas9) en una secuencia del NCBI.

![Distribución de GC de los gRNA candidatos en TP53](output/NM_000546.6_distribucion_GC.png)

*Candidatos en NM_000546.6 (TP53).*

## Qué hace

1. Descarga la secuencia desde el NCBI con Biopython, a partir de su *accession ID*.
2. Localiza todos los protoespaciadores de 20 nt seguidos de un PAM `NGG`, incluidos los solapados.
3. Conserva los que tienen entre 40 % y 60 % de GC.
4. Exporta una tabla CSV y un gráfico de GC por posición.

## Instalación

```bash
git clone https://github.com/bvasquezp/crispr_grna_designer.git
cd crispr_grna_designer
pip install -r requirements.txt
```

El NCBI pide un correo de contacto: edita `Entrez.email` en `src/main.py` antes de usarla.

## Uso

```bash
python src/main.py --id NM_000546.6
```

Los resultados quedan en `output/`.

## Limitaciones

- Analiza solo la hebra entregada, no la complementaria.
- No evalúa *off-targets* ni predice la eficiencia de corte.
- El único filtro de calidad es el contenido de GC.

Es un proyecto de aprendizaje; no sirve por sí solo para elegir guías experimentales.

## Licencia

MIT. Ver [LICENSE](LICENSE).
