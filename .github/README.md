# Finddel analysis scripts

Benchmarks, paper analyses, cluster wrappers and unit tests of [Finddel](https://github.com/wshuai294/Finddel), the
tool that detects long indels in metagenomes from long reads. The software itself (the `finddel` package, its README
and the bundled example) is in that repository; this one holds the code around it.

| Folder | Content |
|--------|---------|
| `bench/` | Simulators, truth sets and scorers of the benchmarks (against sniffles2, cuteSV and SVIM), the regression harness, and the scripts of the analyses and figures of the paper |
| `scripts/` | SLURM wrappers that run Finddel and the analyses on our cluster |
| `tests/` | Unit tests of the `finddel` package (pytest) |

## Use

The three folders belong at the root of a Finddel checkout, next to `finddel/` and `example/`:

```bash
git clone https://github.com/wshuai294/Finddel.git
git clone https://github.com/wshuai294/Finddel_analyses_scripts.git
cp -r Finddel_analyses_scripts/bench Finddel_analyses_scripts/scripts Finddel_analyses_scripts/tests Finddel/
cd Finddel
conda env create -n finddel -f env.yml && conda activate finddel
python -m pytest -n 12 --dist load
```

## Notes

- Many scripts carry the paths of our cluster and of our data; adapt them before use. Some unit tests read data
  that exist only there and are skipped elsewhere.
- Figures and their source data are not in this repository.
- The benchmark tools (sniffles2, cuteSV, SVIM) are not in `env.yml`; install them separately.
