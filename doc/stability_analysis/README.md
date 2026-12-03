# Stage 4 stability analysis (2026-12-03)

Scripts used to diagnose the Stage 4 instability. Run from this directory.

- `vn2.py` - Python replica of one step of the ORIGINAL code path (MLBSWE feq,
  centred link forces, GZS, velocity correction using the previous step's force).
  Matches the Fortran to 1.5e-10 after 60 steps. `python3 vn2.py`
- `vn3.py` - linear stability of Li et al. (2019) WFM / L-M / BG / GZS with and
  without gravity. `python3 vn3.py .`
- `vn4.py` - GZS decomposed term by term. `python3 vn4.py .`
- `fv_ref.py` - independent 1-D finite-volume reference (HLL + hydrostatic
  reconstruction, periodic). `python3 fv_ref.py N bath(0|1) t_end`; env `Q=` sets
  discharge, `LAKE=1` lake at rest.

Findings (spectral radius > 1 = unstable, worst mode = 2dx):
1. MLBSWE feq alone is unstable for u != 0; the centred link force stabilises it
   (WFM, BG neutral).
2. Main cause: GZS term 3(e.u)(e.F_a)/|e_a|^2 with link forces -> 2dx growth.
3. Second cause: `solution` uses F from the previous h (Li eq. 16 uses current F).
4. Not an instability: sum_a S_a != 0 from -u.F_a terms -> steady mass leak.
5. Diagonal prefactor one_12th_e2 = 3w/e^2 vs Li eq. 17 3w/|e_a|^2 = 1/(24e^2).
6. Stage 4 with bed is physically transcritical (Fr ~ 1.13); q = 1 gives Fr ~ 0.86
   but a bore still forms.
No fix has been applied to the solver.
