4_linear_programs - the 5 flux-balance (linear programming) models, solved by Kintecus -linprog   (2026-12-14)
================================================================================================
These five curated BioModels entries are flux-balance (constraint-based) models: SBML Level 3 with the 'fbc'
package and no kinetic laws, so there is no time course to simulate (libRoadRunner cannot run them, and they have
no .kintpack). Each is a linear program:

    maximize  c.v   subject to   S.v = 0  (one balance per species),   lb <= v <= ub   (v = reaction fluxes)

Kintecus solves it with the switch  -linprog:SOLVER:FILE.mps[:MAXITER]  (Kintecus build 2026-12-14c or later,
IMSL DENSE_LP / DLPRS / SLPRS); no MODEL.DAT, SPECIES.DAT or PARM.DAT is read.
SOLVER: 0 automatic with fallback (recommended), 1 DENSE_LP, 2 DLPRS, 3 SLPRS. MAXITER: SLPRS iteration limit.

RESULT: all 5 PASS[4] (Kintecus optimum within 1e-6 of the reference optimum; here within 4.1e-10)

  model            rows  columns  objective (maximize)   reference      Kintecus (solver 0)  solved by   time
  BIOMD0000001046   198     249   biomass                0.02564490525  0.02564490525        DENSE_LP    1 s
  BIOMD0000001061  1114    1149   R_BIOMASS_Ne_iGC535    0.09110127937  0.09110127941        SLPRS       2 s
  BIOMD0000001062  2112    2984   R_BIOMASS_Ec_iDK1463   0.8803305910   0.8803305910         DENSE_LP*   6 s
  BIOMD0000001063  2742    4058   r_2111 (growth)        0.08374770604  0.08374770604        DENSE_LP*  31 s
  BIOMD0000001064   836    1018   R_EX_BIOMASS           96.40232248    96.40232248          SLPRS       2 s
  * automatic order for large models is SLPRS first; on 1062 and 1063 SLPRS stops with IMSL FATAL ERROR 46
    ("dependent rows or columns in the basis matrix": genome-scale stoichiometric matrices have linearly dependent
    rows) and DENSE_LP, which discards dependent constraints, solves. Published values: 1046 0.025645 (FROG),
    1061 0.091101 (FROG; paper 0.091), 1063 0.0837 (paper); 1062 and 1064 have no published number.
  Each solver forced: DENSE_LP passes all 5; SLPRS passes 1046, 1061, 1064; DLPRS passes 1046 (1 s), 1061 (70 s)
  and 1064 (20 s) but had not finished 1062 after 25 minutes - use 0 or 1 for genome-scale models.
  Every PASS is also certified optimal from the duals Kintecus writes (tools/kkt_check.py: duality gap <= 7.2e-8).

REFERENCE: the optimum from the SBML with SciPy linprog (HiGHS dual simplex), independent of Kintecus and IMSL.
The .mps files were also solved by HiGHS 1.16.1 with default tolerances and with feasibility tolerances 1e-10;
all agree to 7.6e-11 or better (<ID>_reference.txt).

PASS[4]: the check (tools/check_lp_solution.py, which reads the .mps with its own parser) requires every species
balance |S.v| <= 1e-6 * max(1, max|v|), every bound kept, and the objective - recomputed from Kintecus' fluxes and
as Kintecus reports it - within 1e-6 (relative) of the reference. FBA optima are usually not unique, so individual
fluxes are not compared.

FILES
  <ID>.mps                     the LP in fixed-format MPS (IMSL READ_MPS reads it). Columns R0001.. = reactions,
                               rows M0001.. = species. MPS minimizes; the objective row holds -c, so
                               fbc objective = -(MPS minimum) = OBJECTIVE_NEGATED in LINPROG.TXT
  <ID>_names.csv               R/M name -> SBML id, name, bounds, objective coefficient
  <ID>_lp.txt                  sizes, objective, sign convention, bound counts, largest number rounding
  <ID>_reference.txt           the reference optimum (three routes)
  <ID>_reference_fluxes.csv    one optimal flux vector from the reference solver
  kintecus_results/            LINPROG.TXT of each model from Kintecus build 2026-12-14c (solver 0), and the
                               report of RUN_LINPROG_CHECKS on that build
  RUN_LINPROG_CHECKS.bat       reruns all 5 through your Kintecus.exe and checks them (linprog_report.txt/.csv)
  tools/run_linprog_checks.py  what the .bat runs (Python 3.8+, no extra packages; --solver, --maxiter, --runner)
  tools/check_lp_solution.py   checks one LINPROG.TXT against its .mps and reference
  tools/kkt_check.py           optimality certificate from the duals in LINPROG.TXT (diagnostic)
  tools/fbc2mps.py             SBML fbc model -> .mps + names + summary (pip install python-libsbml)
  tools/lp_reference.py        the reference solves (pip install scipy highspy python-libsbml)

CONVERT ANOTHER FLUX-BALANCE MODEL
  python tools/fbc2mps.py model.xml --out DIR      then   Kintecus -linprog:0:model.mps
  Numbers in fixed-format MPS have 12 characters. fbc2mps rounds the magnitude (at most 11 characters, leading-dot
  form .1168203202 allowed) and then adds the sign, so +v and -v get identical digits: a reaction that consumes and
  releases equal amounts stays exactly balanced. (An earlier version rounded with the sign included; in 1063 that
  wrote -0.11682032 against +0.1168203202 for the tRNA(Asn) charging cycle, which then balances only at zero
  growth - DENSE_LP correctly returned 0 for that file.)
