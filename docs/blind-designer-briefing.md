# Blind Designer Briefing — Q-Series Discovery Experiment

## Your role

You are the designer of a search space. A computer program will search that space for certain q-series identities. You have **not** seen the target identities, and you must not look them up. That is the entire point of the experiment: to test whether the search method can find these identities when the person who designed the search did not know the answers in advance.

## Background (one paragraph)

We study whether a computer search can rediscover q-series identities of the kind Ramanujan found — series that turn out to be (mock) modular forms. The program enumerates candidate series from a grammar, applies a numerical filter (the "cusp test", see below), and keeps the survivors. Your job is to design the grammar: which expressions the program is allowed to try.

## The grammar you will design

Candidates have the form

$$S = \sum_{n \geq 0} \frac{q^{(a n^2 + b n)/2}}{(s\, q^d; q^d)_n}$$

where $s \in \{+1, -1\}$, and $d, a, b$ are integers. (Here $(x; q)_n = (1-x)(1-xq)\cdots(1-xq^{n-1})$ is the q-Pochhammer symbol.)

You must decide:

1. **The range of $d$** (the "base" of the series). Small positive integers.
2. **The range of $a$** (controls the quadratic growth of the exponent). Small positive integers.
3. **The allowed values of $b$ for each $a$** (for example a rule such as $-a \le b \le 2a$ with $b \equiv a \pmod 2$, or any other rule you judge reasonable).
4. **Which signs $s$ to include** ($+1$ only, $-1$ only, or both).

Guidance: choose ranges that a working mathematician could plausibly have tried by hand — small integers, no fine-tuning. The total number of candidate expressions your ranges generate should stay in the low thousands at most (the computation takes seconds, so cost is not the constraint; the constraint is that the search must be honest, not a dragnet).

## The filter (fixed — not yours to design)

The filter is frozen code and is not part of your task. In outline, it is a necessary condition for (mock) modularity, applied numerically:

- **Growth test:** as $q \to 1^-$, the coefficients of the series must grow like $\exp(C\sqrt{n})$ with a rational growth exponent; irrational growth rules a candidate out.
- **Cusp test:** at roots of unity, the asymptotic expansion of the series must have vanishing subleading coefficients (within a tight numerical tolerance). Candidates failing this at any tested cusp are ruled out; candidates that cannot be tested at any cusp are marked NOT TESTABLE (the filter abstains — it does not guess).

You do not need to implement or modify the filter. You only design the search space it is applied to.

## What you must deliver (pre-registration)

Before any run takes place, write down and send to Phoenix:

1. Your chosen ranges for $d$, $a$, $b$, and the signs $s$.
2. The total number of candidate expressions those ranges generate.
3. One or two sentences of rationale for each choice.

Once submitted, your choices are frozen — they cannot be changed after seeing any result. Please include the date and a one-line statement confirming you have not seen the target identities and have not looked them up.

## Scoring (how your design will be judged)

- There are **16 hidden target identities**.
- The run **passes** if it recovers at least **8 of the 16** targets while examining at most **twice** as many candidates as our reference run (Phoenix will state the reference number when scoring).
- You will learn the score after the run, not before.

## Rules

- Do not read the paper, the code repository, or any list of Ramanujan's formulas while designing.
- Do not search the internet for the targets.
- Do not ask Phoenix for hints about the targets. You may ask about the method (the grammar, the filter, the scoring) as much as you like.
- If you realize you already know one of the targets, say so — that target will be excluded from scoring.

## Time

About 1–2 hours. No coding required, no cost, no GPU — the run itself takes about two minutes on an ordinary laptop.

---

## Fill-in template

```
Designer name:
Date:
Confirmation: I have not seen the target identities and have not looked them up. (yes/no)

d range:
a range:
b rule (for each a):
signs s:
Total candidate expressions:
Rationale (d):
Rationale (a):
Rationale (b):
Rationale (signs):
```
