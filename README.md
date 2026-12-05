# Proof of Pattern, Test 03: The Orion Correlation

Are the three Giza pyramids a map of Orion's Belt? Full episode: https://youtu.be/ (link added on publish)

## Verdict
- **Shape: SIGNAL.** After moving, turning and resizing, the belt fits the pyramid centres with a misfit of 1.1%. Of 429 bright star trios in the sky (magnitude 3.5 or brighter, within 10 degrees), only 1 other fits as well.
- **Star map: NOISE.**
  - The south-east corners of the three pyramids lie on one line (the "Giza diagonal"). Khafre's corner sits 0.3 m from the line, within the accuracy of our coordinates.
  - Corner alignment alone predicts Menkaure's offset at 14.4% of the spacing. The real offset is 14.3%.
  - To match, the sky must be rotated 146 degrees (2550 BC) or 169 degrees (10,500 BC). Kept north-up, the misfit is 11% to 33%.

## Data
- Pyramid centres: Khufu (Wikipedia, 29.9791750 N, 31.1343583 E), Khafre and Menkaure (GeoNames 349500 and 6301906).
- Base sizes: 230.33 m, 215.25 m, 103.4 m.
- Stars: HYG Database v3.8 (astronexus/HYG-Database, `hyg/v3/hyg_v38.csv.gz`). Download it to `data/` before running.

## Run it
```
python orion_test.py   # shape match + sky-wide null -> results.json
python extra.py        # Giza diagonal, corner model, rotation
python epoch.py        # orientation in 2550 BC and 10,500 BC (simple precession model)
```

## Honest limits
- This tests geometry, not intent. The Pyramid Texts link the king to Orion. The layout doesn't need the belt to explain it, but we can't prove the builders never thought of it.
- Pyramid positions are accurate to roughly 10 m, against a layout of about 940 m.
- The epoch test uses a simple precession model, good to a few degrees.

MIT licence. Proof of Pattern / MWK LLC.
