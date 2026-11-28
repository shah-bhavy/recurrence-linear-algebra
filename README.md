# Group 13 — Linear Recurrence and Fibonacci Solver
JG University | BTech CSE | Linear Algebra

## Run (Windows PowerShell)
Extract ZIP, open terminal in Group13, then:
```
python -m pip install -r requirements.txt
python -m app.main
```
Open http://127.0.0.1:5000 . Choose Fibonacci or Tribonacci, or enter comma-separated integer coefficients and initial terms. n starts at zero. Try n=10 (Fibonacci gives 55), n=5 (5), custom 3,2 with 2,5 (n=2 gives 19). The benchmark button may take minutes. The database already contains measured sample runs. Run tests: `python -m unittest discover -s tests -v`. Re-run benchmarks: `python benchmark.py`.

## Design and limitations
Flask, SQLite, Python arbitrary-precision integers, Matplotlib; NumPy only in validation. Custom order 1–3 and bounded integer inputs. Cubic roots use Cardano; repeated/near-repeated roots disable numerical diagonalisation; exact matrix computation still works. DP uses a full table for n <= 10,000 and a rolling table above that to avoid huge memory use; it is not a full memo table at large n. Timings are single-run wall-clock measurements excluding storage, rendering and string conversion. Matrix complexity counts arithmetic operations, not big-integer bit cost. AI-assisted draft; review, understand and adapt before submission, declare assistance. No fabricated team contributions or Git history. Each member must create genuine commits and complete notebook work.
