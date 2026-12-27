# Vibration fatigue in Python

How long does a part last under random vibration? This project answers the question in two ways and compares the results:

1. **Time domain:** count the stress cycles with rainflow counting (ASTM E1049-85) and add up the damage with Miner's rule.
2. **Frequency domain:** estimate the same damage directly from the stress PSD, with Dirlik's method and with the narrow-band formula.

The second way needs no long time signal, which makes it useful with finite element results.

![Synthetic stress signal, its PSD, and the fatigue life from three methods](images/comparison.png)

## Result of the example

A structure with two modes (42 Hz and 155 Hz) is excited by random base acceleration for 10 minutes. The rainflow value is the average of ten synthetic signals.

| Method | Fatigue life | Difference from rainflow |
| --- | --- | --- |
| Rainflow and Miner | 111.4 h | reference |
| Dirlik | 126.2 h | +13 % |
| Narrow band | 90.9 h | -18 % |

For this signal with two separate modes, Dirlik predicts a longer life than rainflow counting, so it is not on the safe side here. The narrow-band formula is. One 10-minute signal alone gives between 104.7 h and 115.4 h.

**All data is synthetic.** The modes, the load and the S-N curve are invented for this example and describe no real component.

## Run it

```bash
pip install -r requirements.txt
python example.py
pytest
```

## What is inside

| File | Content |
| --- | --- |
| `vibfatigue/synthetic.py` | Random signal from a PSD |
| `vibfatigue/response.py` | Stress PSD from base acceleration and vibration modes |
| `vibfatigue/rainflow.py` | Rainflow cycle counting |
| `vibfatigue/damage.py` | S-N curve and Miner's rule |
| `vibfatigue/spectral.py` | Spectral moments, Dirlik, narrow band |

The tests compare the code with the worked example in ASTM E1049, with hand calculations and with closed-form solutions.

## Limits

- Linear structure and stationary Gaussian load
- One stress component, no multiaxial fatigue
- No mean stress correction and no fatigue limit

## References

- ASTM E1049-85, *Standard Practices for Cycle Counting in Fatigue Analysis*
- T. Dirlik, *Application of Computers in Fatigue Analysis*, PhD thesis, University of Warwick, 1985
