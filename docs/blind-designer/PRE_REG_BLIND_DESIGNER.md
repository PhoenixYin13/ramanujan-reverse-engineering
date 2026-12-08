# Blind pre-registration for the q-series discovery experiment

**Designer** Xuanrui Fan
**Prepared for** Phoenix Yin
**Date** 2026-12-08

**Blindness and prior familiarity.** I have not seen the hidden target list or looked up the target identities. I did not search for mock modular functions or related formulas while designing this search. Before the experiment, I had seen similar $q$-series with $q^{n(n-1)}$ in the numerator. That memory influenced my choice of $b$. I do not know whether any formula I saw is among the targets.

## Parameter choices and reasoning

My conjecture is that some of the following series may admit closed forms.

- **Sign $s$.** I take $s=+1$ throughout so that the denominator is a product of the familiar factors $1-q^{jd}$, for $1\leq j\leq n$.
- **Denominator step $d$.** I take every integer $d$ from 1 through 10. This lets me try the same rule across a short consecutive range of steps.
- **Quadratic coefficient $a$.** I am familiar with the factor $(q;q)_n$. Seeing $(q^d;q^d)_n$ in the denominator suggested scaling the numerator exponent along with the denominator step, so I chose $a=d$ and $a=2d$.
- **Linear coefficient $b$.** My first choice was $b=-a$, because the exponent $(an^2+bn)/2$ then becomes $(a/2)n(n-1)$, the shape I remembered. I also include $b=a$ to cover the companion case $(a/2)n(n+1)$.

**Total candidate expressions** 40 before filtering. The ten values of $d$ each give two choices for $a$, two choices for $b$ per $a$, and one sign.

---

## Receipt and verbatim record (added by Phoenix Yin, not by the designer)

- Form received 2026-12-07 22:12 EST (2026-12-08 04:12 CET). The designer's date of 2026-12-08 is consistent with his local time.
- This file reproduces the designer's submission verbatim above. Nothing in it has been edited after receipt.
- The design is frozen as of receipt. It cannot be changed after seeing any result.

Verbatim statements by the designer on WeChat (Chinese, as sent):

- 2026-12-07 20:50 EST: "mock theta 我不认识，没见过，正常的 theta 我见过" / "我没法一下子写出那个求和真的等于谁"
- 2026-12-07 22:16 EST: "我没想过，如果指数是 an² 会怎么样，我总觉得 an(n-1) 比较合理"
- 2026-12-07 22:16 EST: "这下我不能改了哈哈哈"

The second quote is the designer's own explanation of why his grid excludes $b=0$: he never considered the $an^2$ exponent. It is recorded here because it documents the reasoning behind the design, not as a change to it.
