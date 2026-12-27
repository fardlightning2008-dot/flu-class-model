# Close the Class or Send Them Home? A Flu Model for One Classroom

**Track:** Mathematical Systems & Simulation

**Decision:** When flu shows up in a class of 30, should the school close the class once T students are sick, and for how many days? Or is there a cheaper rule that works better?

**One result that matters:** At our baseline (R0 = 1.5), closing the class at 2 known cases cuts infections from **6.5 to 2.5** but costs **155 student-days of school**: about **38 school days lost per infection prevented**. Sending noticed sick students home cuts infections to **1.6** for about **1 student-day per infection prevented**. That makes it roughly 30 times more efficient. Under every assumption we tested, closing a single class never paid off unless one prevented infection is valued at **more than ~21 school days**.

---

## 1. How to reproduce (about 10 seconds)

Requirements: Python 3.10 or newer with `numpy`, `scipy` and `matplotlib` (tested on Python 3.13.15, numpy 2.5.4, scipy 1.18.1, matplotlib 3.11.2).

```
python sir_school.py
```

or open `sir_school.ipynb` in Jupyter or Google Colab and choose *Run all*. Both files contain the same code.

- The random seed is fixed (`SEED = 2026`), so every number in this write-up comes out exactly the same.
- Outputs: the printed tables, `figures/fig1–fig4.png` and `results/summary.json` (every number below).
- **To reproduce the headline result:** run the script and read the table under "Baseline decision". The row `T=2` shows 2.45 infections and 155.1 student-days lost. The "Alternative" line shows 1.56 infections and 4.8 student-days.
- No data download or account is needed. All inputs are assumptions written in the code and listed in section 2.

## 2. The model

### Variables, units and assumptions
| Symbol | Meaning | Unit | Baseline | Tested |
|---|---|---|---|---|
| N | students in the class | students | 30 | – |
| I0 | infected students on day 0 | students | 1 | – |
| 1/γ | mean infectious period | days | 4 | 3, 4, 6 |
| R0 | infections caused by one sick student in a fully susceptible class (R0 = β/γ) | infections per case | 1.5 | 0.8–3.0 |
| β | transmission rate, R0·γ | per day | 0.375 | – |
| e | share of in-class transmission removed while closed | – | 0.7 | 0.3–0.9 |
| T | closure threshold (currently sick students known to the school) | students | policy | 1–8, never |
| D | closure length | school days | 5 | 3, 5, 7 |
| delay | lag before the school counts a case | days | 1 | 0, 1, 2 |
| p | share of sick students noticed and sent home (isolation policy) | – | 0.6 | 0.3, 0.6, 0.9 |
| 1/σ | mean time until a noticed student is sent home | days | 1 | – |
| w | how many school days one prevented infection is worth (a value judgement) | student-days | – | 2–40 |

**Why these values:** seasonal flu has a median reproduction number of about 1.3, and pandemic strains run about 1.5–1.8 (Biggerstaff et al., 2014). Children in a shared classroom mix closely, so we use 1.5 as the baseline and test 0.8–3.0. A 4-day infectious period matches flu being most contagious in the first days of illness (CDC). We test 3–6 days. *e* is not 1 because students still meet outside class.

### Equations
Deterministic SIR (Kermack & McKendrick, 1927), used for validation:

$$\frac{dS}{dt} = -\beta(t)\frac{SI}{N},\qquad \frac{dI}{dt} = \beta(t)\frac{SI}{N}-\gamma I,\qquad \frac{dR}{dt}=\gamma I,\qquad \beta(t)=\begin{cases}\beta(1-e) & \text{class closed}\\ \beta & \text{open}\end{cases}$$

**Stochastic SIR, used for the decision.** A class has only 30 students, so chance matters: many introductions fade out on their own. Average curves would hide this. We simulate exact random events with the Gillespie algorithm (Gillespie, 1977). The next event is either an infection, at rate β(t)·S·I/N, or a recovery, at rate γ·I. Each policy is run **2,000 times with the same seed**, so the policies are compared fairly.

**Policy A: close the class.** At the start of each school day, if the number of sick students counted `delay` days ago is ≥ T, the class closes for D days. Cost = closed days × 30 student-days.

**Policy B: send sick students home.** The class stays open. Each new case is noticed with probability p and sent home at rate σ, after which they don't infect classmates. Cost = student-days spent at home. This overstates the cost, because sick students would usually miss school anyway.

**Decision rule.** Total cost = w × infections + student-days lost. For each option we compute the **break-even value** w\* = student-days lost ÷ infections prevented. An option is worth using only if one prevented infection is worth more than w\* school days.

**Why it works (analytic).** Under Policy B, a noticed student stays in class for 1/(γ+σ) days on average instead of 1/γ, so the effective reproduction number is

$$R_{iso} = R_0\Big[(1-p) + p\frac{\gamma}{\gamma+\sigma}\Big] = 0.52\,R_0 \text{ at baseline}.$$

At R0 = 1.5 this gives R_iso = 0.78 < 1, so outbreaks die out. Isolation alone keeps R below 1 as long as **R0 < 1.92**.

## 3. Validation

**Figure 1** (`figures/fig1_validation.png`)

1. **Deterministic model vs. an exact formula.** The final share infected must solve z = 1 − e^(−R0·z), and z = 0 when R0 ≤ 1. Our ODE solver matches it to within 5×10⁻⁶ for every R0 from 0.8 to 3.0. When R0 = 0.8, there is no outbreak, as the theory says.
2. **Stochastic model vs. branching-process theory.** With N = 1,000 and one starting case, the chance of a major outbreak should be 1 − 1/R0. Simulated over 400 runs: 0.177 vs 0.167 (R0 = 1.2), 0.335 vs 0.333 (1.5), 0.515 vs 0.500 (2.0), 0.585 vs 0.600 (2.5), 0.640 vs 0.667 (3.0). All are within the 95% confidence interval.
3. **Stochastic outbreak size vs. the final-size equation.** The average size of major outbreaks matches z within 0.005 at every R0 tested.
4. **Baseline comparison.** Every policy is compared with "never close": 6.55 infections on average, but 22 or more in the worst 10% of runs.
5. **Monte Carlo error.** The standard error of mean infections is at most 0.19 (from 2,000 runs), far smaller than the gaps between policies.

## 4. Results (baseline R0 = 1.5, D = 5, e = 0.7, delay = 1)

| Option | Infections (mean) | Worst 10% | Student-days lost | Days lost per infection prevented |
|---|---|---|---|---|
| Never close | 6.55 | 22 | 0 | – |
| Close at T = 8 | 6.11 | 19 | 22 | 51 |
| Close at T = 4 | 4.49 | 13 | 92 | 45 |
| Close at T = 2 | 2.45 | 7 | 155 | **38** |
| Close at T = 1 | 0.66 | 2 | 242 | 41 |
| **Send sick students home** | **1.56** | **5** | **4.8** | **1.0** |

`figures/fig3_tradeoff.png` shows the trade-off: every closure threshold lies on a costly line, while isolation sits in the bottom-left corner (few infections, few days lost). `figures/fig2_epidemic_curves.png` shows 25 random outbreaks with and without closure.

## 5. Sensitivity: what would change the recommendation?

We changed one input at a time (1,000 runs each; full output in `results/summary.json`; `figures/fig4_sensitivity.png`).

| Input changed | Range | Closure break-even w\* | Isolation w\* | Recommendation holds? |
|---|---|---|---|---|
| R0 | 0.8 → 3.0 | 67 → 21 | 2.6 → 1.2 | Yes |
| Closure effectiveness e | 0.3 → 0.9 | 81 → 26 | – | Yes |
| Closure length D | 3 / 5 / 7 days | 32 / 36 / 34 | – | Yes |
| Counting delay | 0 / 1 / 2 days | 30 / 36 / 40 | – | Yes |
| Infectious period | 3 / 4 / 6 days | 29 / 36 / 46 | 0.7 / 0.9 / 1.4 | Yes |
| Share noticed p | 0.3 / 0.6 / 0.9 | – | 1.5 / 0.9 / 0.7 (infections 3.7 / 1.5 / 0.5) | Yes |

**What we learn:**
- Closure gets "cheaper" as flu becomes more contagious (higher R0) and when closing really stops contact (high e). Even in the best case it still costs **about 21 school days per infection prevented**.
- Faster counting helps closure: a shorter delay means a lower w\*. Reacting late is the worst choice.
- Isolation depends mainly on **how many sick students are noticed**. At p = 0.3, it still prevents 2.8 of 6.5 infections.

## 6. Recommendation

1. **Don't close a class for ordinary seasonal flu.** Instead, send noticed sick students home and encourage parents to keep sick children home. This prevents most infections at about 1 school day each.
2. **Consider closing only when** (a) isolation alone cannot hold R below 1, meaning R0 above ~1.9 with about 60% of cases noticed, **and** (b) one prevented infection is worth more than about 20 school days. An example is a class with a medically vulnerable student, or a severe pandemic strain. In that case, close **early** (at 1–2 known cases) and act within a day, because late closures cost the most per infection prevented.

**Trade-off.** Closure protects the most when used very early (T = 1 gives 0.66 infections). It does so by spending about 240 student-days on outbreaks that, in most runs, would have fizzled out anyway.

## 7. Limitations: when this model would mislead

- **Equal mixing.** SIR assumes every student is equally likely to meet every other. Real classes have friend groups and seating plans, so spread can be faster within a group and slower across groups.
- **One class only.** We ignore spread to families, other classes and the wider community, and new cases arriving from outside. If closure stops a chain that would reach a whole school or vulnerable relatives, the true value of w is higher. Our break-even numbers then show how high it would need to be.
- **Spread before symptoms.** We model the time before a student is noticed only as a 1-day average delay. If most spread happens before symptoms (as with some viruses), isolation works much worse and closure looks relatively better.
- **Compliance.** We assume students sent home stay home and that closure removes a fixed share e of contact.
- **Synthetic inputs.** There is no real outbreak data. Parameters come from published ranges and are tested over wide ranges. The model shows *how the decision depends* on R0, e, p and w, not exact predictions for a specific school.
- **w is a value judgement.** The model can't say how much a missed school day is worth compared with an illness. It shows where the answer flips so the decision-maker can choose.

## 8. Sources and credits

- Kermack, W. O., & McKendrick, A. G. (1927). A contribution to the mathematical theory of epidemics. *Proc. R. Soc. Lond. A*, 115, 700–721. (SIR model, final-size equation)
- Gillespie, D. T. (1977). Exact stochastic simulation of coupled chemical reactions. *J. Phys. Chem.*, 81(25), 2340–2361. (simulation algorithm)
- Keeling, M. J., & Rohani, P. (2008). *Modeling Infectious Diseases in Humans and Animals.* Princeton University Press. (major-outbreak probability 1 − 1/R0)
- Biggerstaff, M., Cauchemez, S., Reed, C., Gambhir, M., & Finelli, L. (2014). Estimates of the reproduction number for seasonal, pandemic, and zoonotic influenza: a systematic review. *BMC Infectious Diseases*, 14, 480.
- CDC, "How Flu Spreads" (contagious period).
- Software: Python, NumPy, SciPy, Matplotlib.

**Team:** _[your name(s) and what each person did]_

## 9. AI assistance disclosure

- **Tool:** Claude (Anthropic), via Claude Code.
- **What it helped produce:** the first draft of the simulation code (`sir_school.py` / `.ipynb`), the charts and a draft of this write-up.
- **What I did and how I checked it:** _[fill in honestly, for example: chose the question and the parameter ranges; reran the code and confirmed the numbers above; checked the validation results against the final-size equation and the 1 − 1/R0 formula; checked the R_iso formula by hand; edited the recommendation.]_
