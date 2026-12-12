# AMCLIM
This is the working directory for the development of the AMmonia-CLIMate, so-called, AMCLIM, which is a dynamical process-based emission model to quantify ammonia emissions from agricultural practices.
Currently, there are three sub-directories, namely a) input_files, b) model, and c) outputs.

Model inlcudes three main modules (components) for simulations, namely a) HOUSING, b)MMS, c)LAND.

## Running AMCLIM (v1.1)

All modules are run from `model_v3` with one script, `amclim_run.py`:

```
mpirun -n <ranks> python amclim_run.py chemfert --crops wheat rice --ferts urea --methods surf disk
mpirun -n <ranks> python amclim_run.py manure --livestock DAIRY_CATTLE
mpirun -n <ranks> python amclim_run.py grazing --livestock BEEF_CATTLE
python amclim_run.py housing --livestock PIG1
```

`python amclim_run.py <module> --help` lists the options. The old main scripts
(`AMCLIM-LAND-chemfert-main.py <crop>`, `AMCLIM-LAND-manurefert-main.py <livestock>`,
`AMCLIM-LAND-grazing-main.py <livestock>`, `AMCLIM-HOUSING-MMS-main.py <livestock>`) still work and
call `amclim_run.py`. The machine is chosen with `AMCLIM_MACHINE` (see `model_v3/CONFIG/config.py`
and `CONFIG/machines.example.yaml`), the urease scheme with `CONFIG_urease` or `AMCLIM_UREASE=1`.
Changes since v1.0 are listed in `CHANGELOG.md`; the regression test is described in
`model_v3/tests/README.md`.

You are enouraged to contact Jize Jiang (jize.jiang@usys.ethz.ch/jize.jiang@ed.ac.uk) for further information/how to use the model etc.
