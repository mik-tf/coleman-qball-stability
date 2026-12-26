---
title: "Certified Branch, Turning Point, and Vakhitov-Kolokolov Spectral Stability of Three-Dimensional Coleman Q-Balls"
author: "Michaël Perreault"
description: "A computer-assisted proof of the full stability diagram of the ground-state Q-balls of the sextic model in three space dimensions, for every coupling above the vacuum bound: one charge minimum, one absolute stability frequency, index one, and certified values."
date: "2026-12-26"
format: "article"
toc: false
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Certified stability diagram of Coleman Q-balls"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    \usepackage{needspace}
    \numberwithin{theorem}{section}\numberwithin{lemma}{section}
    \newtheorem{proposition}[theorem]{Proposition}
    \makeatletter\AtBeginDocument{\let\c@corollary\c@theorem\let\thecorollary\thetheorem}\makeatother
    ```
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** Q-balls are localized, non-topological solitons $\varphi=e^{i\omega t}f(r)$ of a complex scalar field with a conserved charge. We consider the standard sextic model $U(f)=\frac12f^2-\frac12f^4+\frac{\gamma}{6}f^6$ in three space dimensions, for every coupling $\gamma>3/4$, where Q-balls exist exactly for $\omega_{\min}<\omega<1$ with $\omega_{\min}^2=1-3/(4\gamma)$. We prove, with computer assistance, the complete stability diagram of the ground-state branch. For each $\gamma>3/4$ there are exactly two transition frequencies $\omega_{\min}<\omega_{\mathrm{abs}}<\omega_c<1$. The charge $Q(\omega)$ decreases strictly on $(\omega_{\min},\omega_c)$, has a nondegenerate minimum at $\omega_c$, and increases strictly on $(\omega_c,1)$. The energy satisfies $E<Q$ exactly on $(\omega_{\min},\omega_{\mathrm{abs}})$. The Q-balls are orbitally stable on $(\omega_{\min},\omega_c)$, and they are unstable, with an exponentially growing radial mode, on $(\omega_c,1)$. Both transition frequencies are smooth and strictly increasing in $\gamma$, and $\omega_{\mathrm{abs}}>0.817570$, $\omega_c>0.917328$ hold for all couplings. At $\gamma=1$ we certify $\omega_{\mathrm{abs}}\in[0.872410338,0.872410340]$ and $\omega_c\in[0.941473853,0.941473862]$. The two-parameter problem is reduced to one curve of profiles on $0\le\mu<3/4$. This curve is covered by 15672 boxes in outward-rounded binary64 arithmetic, and by an analytic trial-function argument with interval checks in the thin-wall limit $\mu\to3/4$. The mass curve of the cubic-quintic Schrödinger equation has, as a by-product, exactly one critical point.

**Keywords.** Q-balls; non-topological solitons; Vakhitov-Kolokolov criterion; orbital stability; computer-assisted proof; interval arithmetic; cubic-quintic Schrödinger equation.

*Version 1.0.1, 2026-12-26. DOI: [10.5281/zenodo.25643732](https://doi.org/10.5281/zenodo.25643732). CC BY 4.0.*

# Introduction {#sec.intro}

A complex scalar field with a global phase symmetry can carry its charge in a localized lump that rotates in the internal space. Rosen [Ros68] and Friedberg, Lee and Sirlin [FLS76] studied such non-topological solitons, and Coleman [Col85] named them Q-balls and described the thin-wall limit. The reviews [LP92, NS20] present the physical theory. The model with a sextic potential is the standard example. Its Lagrangian density is

$$
\mathcal L=\tfrac12|\partial_t\varphi|^2-\tfrac12|\nabla\varphi|^2-U(|\varphi|),\qquad U(f)=\tfrac12f^2-\tfrac12f^4+\tfrac{\gamma}{6}f^6 .\tag{1.1}
$$

Here $x\in\mathbb R^3$, the mass and the quartic coupling are scaled out, and $\gamma>3/4$ ensures that $U(f)>0$ for $f\ne0$. A Q-ball $\varphi=e^{i\omega t}f(r)$ with $f>0$ solves

$$
-\Delta f+(1-\omega^2)f-2f^3+\gamma f^5=0,\qquad f(r)\to0\ \ (r\to\infty). \tag{1.2}
$$

Its charge and energy are

$$
Q=\omega\int f^2,\qquad E=\int\Big(\tfrac12\omega^2f^2+\tfrac12|\nabla f|^2+U(f)\Big). \tag{1.3}
$$

Numerical work gives a well-known picture [FLS76, LP92, TCS08, MS12, HRRV21]. The charge is large near $\omega_{\min}$ and near $1$, with one minimum at a frequency $\omega_c$ between them. The energy per charge crosses the mass of the free particle once, at a frequency $\omega_{\mathrm{abs}}<\omega_c$. This gives three regimes.

- For $\omega_{\min}<\omega<\omega_{\mathrm{abs}}$ the Q-ball is stable and lighter than $Q$ free particles.
- For $\omega_{\mathrm{abs}}<\omega<\omega_c$ it is stable, although it is heavier than $Q$ free particles.
- For $\omega_c<\omega<1$ it is unstable.

The link between stability and the sign of $dQ/d\omega$ goes back to Vakhitov and Kolokolov [VK73] for wave beams. It was proved for Klein-Gordon and general Hamiltonian equations by Shatah [Sha83], Shatah and Strauss [SS85], Weinstein [Wei85] and Grillakis, Shatah and Strauss [GSS87]. The criterion needs two inputs that depend on the profile: the number of negative directions of the linearized operator, and the sign of $dQ/d\omega$. The first is known here [KOPV17, LRN20]. The second is a global question about a family of nonlinear profiles. The present paper answers it, for all couplings at once, and gives certified values.

## Results {#sec.results}

Throughout, $\gamma>3/4$, and $f_\omega$ is the positive radial solution of (1.2). It exists exactly for $\omega_{\min}<\omega<1$ and is unique [BL83, ST00, KOPV17, LRN20]. The case $\omega>0$ is enough by symmetry.

```{=latex}
\begin{theorem}[One turning point]\label{thm.turn}
Let $\gamma>3/4$ and $\omega_{\min}=\sqrt{1-3/(4\gamma)}$.
\begin{enumerate}[label=(\arabic*)]
\item There is exactly one $\omega_c(\gamma)\in(\omega_{\min},1)$ with $dQ/d\omega=0$. Moreover $dQ/d\omega<0$ on $(\omega_{\min},\omega_c)$, $dQ/d\omega>0$ on $(\omega_c,1)$, and $d^2Q/d\omega^2>0$ at $\omega_c$.
\item $Q(\omega)\to\infty$ as $\omega\to\omega_{\min}$ and as $\omega\to1$. Hence every charge $Q>Q(\omega_c)$ is carried by exactly two positive radial Q-balls, $Q=Q(\omega_c)$ by one, and $Q<Q(\omega_c)$ by none.
\item $\omega_c$ is a smooth, strictly increasing function of $\gamma$, and $\gamma(1-\omega_c^2)$ is strictly decreasing in $\gamma$, with $0.1021811<\gamma(1-\omega_c^2)<0.1188818$. In particular $\omega_c(\gamma)>0.917328$ for every $\gamma>3/4$.
\end{enumerate}
\end{theorem}
```

<!-- statement
id: thm-turn
label: PROVED
certificate: [results/sweep_1.txt, results/sweep_2.txt, results/sweep_3.txt, results/thinwall.txt, results/brackets.txt]
-->

```{=latex}
\begin{theorem}[Absolute stability]\label{thm.abs}
Let $\gamma>3/4$. There is exactly one $\omega_{\mathrm{abs}}(\gamma)\in(\omega_{\min},1)$ with $E=Q$. It satisfies $\omega_{\mathrm{abs}}<\omega_c$. Moreover $E<Q$ on $(\omega_{\min},\omega_{\mathrm{abs}})$ and $E>Q$ on $(\omega_{\mathrm{abs}},1)$. The function $\omega_{\mathrm{abs}}$ is smooth and strictly increasing in $\gamma$, with $0.2189411<\gamma(1-\omega_{\mathrm{abs}}^2)<0.2486833$. In particular $\omega_{\mathrm{abs}}(\gamma)>0.817570$ for every $\gamma>3/4$.
\end{theorem}
```

<!-- statement
id: thm-abs
label: PROVED
certificate: [results/sweep_1.txt, results/sweep_2.txt, results/sweep_3.txt, results/thinwall.txt, results/brackets.txt]
-->

Let $L_+=-\Delta+(1-\omega^2)-6f^2+5\gamma f^4$ and $L_-=-\Delta+(1-\omega^2)-2f^2+\gamma f^4$ be the two parts of the linearized operator at $f=f_\omega$.

```{=latex}
\begin{theorem}[Index and stability]\label{thm.stab}
Let $\gamma>3/4$, $\omega_{\min}<\omega<1$ and $\mu=\gamma(1-\omega^2)$.
\begin{enumerate}[label=(\arabic*)]
\item $L_+$ has exactly one negative eigenvalue, it is simple, and $\ker L_+=\mathrm{span}\{\partial_1f,\partial_2f,\partial_3f\}$. On radial functions the rest of the spectrum of $L_+$ lies in $[0.749(1-\omega^2),\infty)$ if $\mu\le0.7311$, and in $[\tfrac{9}{20\gamma},\infty)$ if $\mu\ge0.731$.
\item If $\omega<\omega_c(\gamma)$, the Q-ball is orbitally stable in the energy space $H^1\times L^2$, and the linearized equation has no exponentially growing mode.
\item If $\omega>\omega_c(\gamma)$, the linearized equation has a radial mode that grows like $e^{\lambda t}$ with $\lambda>0$, and the Q-ball is orbitally unstable.
\end{enumerate}
\end{theorem}
```

<!-- statement
id: thm-stab
label: PROVED
certificate: [results/sweep_1.txt, results/sweep_2.txt, results/sweep_3.txt, results/thinwall.txt]
-->

Orbital stability means the following. For every $\varepsilon>0$ there is $\delta>0$ such that an energy-space solution with conserved energy and charge that starts $\delta$-close to the Q-ball stays $\varepsilon$-close to the set of its translates and phase rotations on its interval of existence. In the window $\omega_{\mathrm{abs}}<\omega<\omega_c$ this holds although $E>Q$.

```{=latex}
\begin{theorem}[Certified values]\label{thm.values}
For the couplings listed in Tables \ref{tab.main} and \ref{tab.abs}, the transition frequencies lie in the intervals given there. The exact binary64 end points are in Table \ref{tab.hex} and in the file \texttt{results/brackets.txt}.
\end{theorem}
```

<!-- statement
id: thm-values
label: PROVED
certificate: [results/brackets.txt]
-->

For the canonical coupling $\gamma=1$, the certified transition frequencies are $\omega_{\min}=1/2$, $\omega_{\mathrm{abs}}\in[0.872410338,0.872410340]$ and $\omega_c\in[0.941473853,0.941473862]$. Figure \ref{fig.phase} displays the complete stability diagram in the $(\omega,\gamma)$ plane, showing how the three boundary curves separate the parameter plane into its four regimes.

![The certified phase diagram. For each coupling $\gamma>3/4$ the Q-balls fill the interval $\omega_{\min}<\omega<1$. The two curves are the absolute stability frequency and the frequency of least charge. The circles mark the certified brackets, which are far smaller than the symbols. \label{fig.phase}](figures/fig1_phase.png)

<!-- audio-description
A plane with the frequency omega and the coupling gamma. Three curves rise with gamma: the lower end of the Q-ball range, the absolute stability frequency, and the turning frequency. They separate four regions: no Q-balls, stable Q-balls lighter than free particles, stable Q-balls heavier than free particles, and unstable Q-balls.
-->

The proof reduces the two-parameter problem to one curve of profiles. After scaling, a single positive function $N(\mu)$ of the combined parameter $\mu=\gamma(1-\omega^2)\in(0,3/4)$, given by the squared $L^2$ norm of the rescaled profile $g_\mu$, decides all signs. The same function is the mass curve of the cubic-quintic Schrödinger equation.

```{=latex}
\begin{corollary}[Cubic-quintic Schr\"odinger equation]\label{cor.nls}
Let $u_\nu$ be the positive radial solution of $-\Delta u+u^5-u^3+\nu u=0$ in $\mathbb R^3$, $0<\nu<3/16$. The mass $\int u_\nu^2$ has exactly one critical point $\nu_*$ on $(0,3/16)$. It is a nondegenerate minimum, and $\nu_*\in[0.02554529971,0.02554530348]$.
\end{corollary}
```

<!-- statement
id: cor-nls
label: PROVED
certificate: [results/sweep_1.txt, results/sweep_2.txt, results/sweep_3.txt, results/thinwall.txt, results/brackets.txt]
-->

## Relation to earlier work {#sec.prior}

**The mass curve.** Killip, Oh, Pocovnicu and Vişan [KOPV17] studied the cubic-quintic Schrödinger equation in three dimensions. They proved uniqueness and nondegeneracy of the profile, and they conjectured from numerical work that its mass has a single minimum. Lewin and Rota Nodari [LRN20] proved uniqueness and nondegeneracy for general double powers, found the behaviour of the mass at both ends, and stated a general form of the conjecture. Carles, Klein and Sparber [CKS23] computed the curve numerically. The preprints of Zhang and Zhu [ZZ23] and of Zhang, Wang and Zhu [ZWZ25] announce analytic proofs of the conjecture. Their argument identifies the turning frequency with a level of the ratio $\beta=\|u\|_6^6/\|\nabla u\|_2^2$. Hajaiej [Haj26] recently proved that $M'<0$ for $\nu\le3267/230200$ and $M'>0$ for $\nu\ge69/400$, and he states that the mass has strictly negative slope at the level $\beta=1/3$, so that the identification used in [ZWZ25] needs reconciliation with this bound. Luo [Luo26] treats other pairs of powers. Corollary \ref{cor.nls} does not use these works. It is an independent, computer-assisted proof for the cubic-quintic case, and it agrees with the interval left open in [Haj26]. We do not prove the second conjecture of [KOPV17], on the monotonicity of $\beta$.

**Q-balls.** The stability criterion in terms of $dQ/d\omega$ is classical [FLS76, Sha83, SS85, GSS87]. Mai and Schweitzer [MS12] computed the stability properties of the sextic model numerically at a fixed parameter choice, Tsumagari, Copeland and Saffin [TCS08] studied both limits, and Heeck, Rajaraman, Riley and Verhaaren [HRRV21] gave accurate approximations. Panin and Smolyakov [PS17] showed that the criterion does not carry over directly to gauged Q-balls. Note that the turning point of $Q(\omega)$ is not the turning point of the mass curve of Corollary \ref{cor.nls}. The factor $\omega$ in $Q=\omega\int f^2$ moves it, by an amount that depends on $\gamma$, and the two agree only as $\gamma\to\infty$.

**Computer-assisted proofs.** Rigorous numerics have been used for the spectral properties of the cubic problem in three dimensions [CLS24], for the linear stability of the Skyrmion [CDSS16], and for gap solitons [AGL26]. In our search we found no earlier proof that $Q(\omega)$ has a single critical point in the model (1.1), no proof of the three-regime diagram, and no certified values of $\omega_{\mathrm{abs}}$ or $\omega_c$. This is a statement about a limited search conducted in December 2026 covering arXiv, Crossref and general web search (Google Scholar, MathSciNet, zbMATH and Zulip were not searched).

**Units and equations.** Integrals without a domain are over $\mathbb R^3$ with Lebesgue measure. The quantities $P$, $B$ of Section \ref{sec.rescaled} and all norms in Section \ref{sec.cert} use the radial measure $r^2\,dr$, without the factor $4\pi$. A prime on $Q$, $E$ is $d/d\omega$, and a prime on $N$, $P$ is $d/d\mu$.

# Reduction to one curve {#sec.reduction}

## The profile equation {#sec.profile}

Put $f(x)=\gamma^{-1/2}g(\gamma^{-1/2}x)$ and $\mu=\gamma(1-\omega^2)$. Then (1.2) becomes

$$
-\Delta g+\mu g-2g^3+g^5=0,\qquad 0<\mu<\tfrac34 . \tag{2.1}
$$

```{=latex}
\needspace{7\baselineskip}
```

The bound $\mu<3/4$ is the condition $\omega>\omega_{\min}$. Pohozaev's identity excludes solutions for $\mu\ge3/4$, and [BL83] gives existence for $0<\mu<3/4$. In the original variables, completing the square gives

$$
U(f)\ge\tfrac12\omega_{\min}^2f^2 . \tag{2.2}
$$

Let $g_\mu$ be the positive radial solution. It is unique and nondegenerate on radial functions [ST00, KOPV17, LRN20], so $\mu\mapsto g_\mu$ is smooth by the implicit function theorem. Set $N(\mu)=\int g_\mu^2$. Since $\int f^2=\gamma^{1/2}N(\mu)$ and $d\mu/d\omega=-2\gamma\omega$,

$$
Q=\gamma^{1/2}\omega N(\mu),\qquad \frac{dQ}{d\omega}=-\gamma^{1/2}h_\gamma(\mu),\qquad h_\gamma(\mu)=2(\gamma-\mu)N'(\mu)-N(\mu). \tag{2.3}
$$

The coupling enters (2.3) only as a number, not through the profile. This is the reason why one curve is enough.

```{=latex}
\begin{lemma}[Three sign conditions]\label{lem.abc}
Suppose that $0<\mu_1<\mu_2<3/4$ and that
\begin{enumerate}[label=(\Alph*)]
\item $N'<0$ on $(0,\mu_1]$,
\item $NN''-3(N')^2>0$ on $[\mu_1,\mu_2]$,
\item $2(\tfrac34-\mu)N'>N$ on $[\mu_2,\tfrac34)$.
\end{enumerate}
Then $N$ has exactly one critical point $\mu_0$ on $(0,3/4)$, and it is a nondegenerate minimum. For every $\gamma\ge3/4$ the function $h_\gamma$ has exactly one zero $\mu_c(\gamma)$ on $(0,3/4)$, with $h_\gamma<0$ to its left, $h_\gamma>0$ to its right and $h_\gamma'(\mu_c)>0$. The function $\mu_c$ is smooth and strictly decreasing in $\gamma$, with values in $(\mu_0,\mu_c(\tfrac34)]$.
\end{lemma}
```

<!-- statement
id: lem-abc
label: PROVED
-->

```{=latex}
\begin{proof}
At a zero of $N'$, neither (A) nor (C) holds, so (B) holds and gives $N''>0$. Since $N'<0$ near $0$ and $N'>0$ near $3/4$, there is exactly one zero.

Where (A) holds, $h_\gamma\le -N<0$, because $\gamma-\mu>0$. Where (C) holds, $N'>0$ and $h_\gamma\ge2(\tfrac34-\mu)N'-N>0$. So a zero of $h_\gamma$ lies in the range of (B), and there is at least one. At a zero, $2(\gamma-\mu)=N/N'$ with $N'>0$, and
\[
h_\gamma'=2(\gamma-\mu)N''-3N'=\frac{NN''-3(N')^2}{N'}>0 .
\]
All zeros are therefore crossings from negative to positive, and there is exactly one. On the curve $h_\gamma=0$ we have $\gamma=\gamma_c(\mu):=\mu+N/(2N')$, and
\[
\gamma_c'(\mu)=\frac32-\frac{NN''}{2(N')^2}<0
\]
by (B). Hence $\mu_c$, the inverse function, is smooth and strictly decreasing. Since $N'(\mu_c)>0$, we have $\mu_c>\mu_0$.
\end{proof}
```

## The rescaled profile {#sec.rescaled}

Put $g_\mu(x)=\sqrt\mu\,h(\sqrt\mu\,x)$. Then

$$
-\Delta h+h-2h^3+\mu h^5=0,\qquad L=-\Delta+1+V,\quad V=-6h^2+5\mu h^4 , \tag{2.4}
$$

which is regular at $\mu=0$, where it is the cubic equation. With

$$
P(\mu)=\int_0^\infty h^2r^2dr,\qquad B(\mu)=\int_0^\infty h^6r^2dr,\qquad a=\mu P'-\tfrac12P , \tag{2.5}
$$

we have $N=4\pi\mu^{-1/2}P$, $N'=4\pi\mu^{-3/2}a$ and $N''=4\pi\mu^{-5/2}(\mu^2P''-\mu P'+\frac34P)$. For $\mu>0$ the three conditions of Lemma \ref{lem.abc} become

$$
\begin{aligned}
&\text{(A)}\quad a<0,\\
&\text{(B)}\quad P\big(\mu^2P''-\mu P'+\tfrac34P\big)-3a^2>0,\\
&\text{(C)}\quad 2\big(\tfrac34-\mu\big)a-\mu P>0 .
\end{aligned} \tag{2.6}
$$

The derivatives $p=\partial_\mu h$ and $q=\partial_\mu^2h$ solve

$$
Lp=-h^5,\qquad Lq=-(V_h\,p^2+10h^4p),\qquad V_h=-12h+20\mu h^3 , \tag{2.7}
$$

and $P'=2\int hp\,r^2dr$, $P''=2\int(p^2+hq)\,r^2dr$.

## Energy per charge {#sec.energy}

Let $I=\int f^2$ and $G=\int|\nabla f|^2$. Pohozaev's identity gives $E-\omega Q=G/3$. Define

$$
\theta(\mu)=\frac{\mu B(\mu)}{3P(\mu)} . \tag{2.8}
$$

```{=latex}
\needspace{7\baselineskip}
```

Multiplying (2.4) by $h$, and combining with Pohozaev's identity, we get $\int|\nabla h|^2=3\int h^2-\mu\int h^6$. In the original variables this is $G/(3I)=(1-\omega^2)(1-\theta)$. Hence $0<\theta<1$ and

$$
\frac EQ=\omega+\frac{(1-\omega^2)(1-\theta)}{\omega},\qquad E<Q\iff(1+\omega)\,\theta(\mu)>1 . \tag{2.9}
$$

```{=latex}
\begin{lemma}[Crossing of $E=Q$]\label{lem.eq}
Assume the conditions of Lemma \ref{lem.abc}, and assume $2(\tfrac34-\mu)N'\ge cN$ near $\mu=\tfrac34$ with some $c>0$. Then for each $\gamma>3/4$ the ratio $E/Q$ increases strictly from $\omega_{\min}$ to a value above $1$ on $(\omega_{\min},\omega_c]$, and decreases strictly to the limit $1$ on $[\omega_c,1)$. The unique solution $\omega_{\mathrm{abs}}$ of $E=Q$ is smooth and strictly increasing in $\gamma$, and $\gamma(1-\omega_{\mathrm{abs}}^2)$ is strictly decreasing.
\end{lemma}
```

<!-- statement
id: lem-eq
label: PROVED
-->

```{=latex}
\begin{proof}
The function $E-\omega Q$ has derivative $-Q$ in $\omega$, because $f_\omega$ is a critical point of the action. So $E'=\omega Q'$ and
\[
\Big(\frac EQ\Big)'=\frac{Q'(\omega Q-E)}{Q^2}=-\frac{Q'G}{3Q^2} .
\]
By (2.3) and Lemma \ref{lem.abc}, $Q'<0$ on $(\omega_{\min},\omega_c)$ and $Q'>0$ on $(\omega_c,1)$. This gives the monotonicity.

\emph{Limit at $\omega=1$.} By (2.9),
\[
\frac EQ-1=(1-\omega)\Big[\frac{(1+\omega)(1-\theta)}{\omega}-1\Big].
\]
As $\omega\to1$ we have $\mu\to0$ and $\theta\to0$, so $E/Q\to1$. Since $E/Q$ decreases strictly on $[\omega_c,1)$, it is larger than $1$ there.

\emph{Limit at $\omega_{\min}$.} Write $\varepsilon=\frac34-\mu$ and $G_g=\int|\nabla g_\mu|^2$. The action of (2.1) equals $G_g/3$ and has $\mu$-derivative $N/2$, so $G_g'=\frac32N$. From $N'/N\ge c/(2\varepsilon)$ we get $N\to\infty$. Fix $\delta>0$ small. For $0<\varepsilon<\delta$ we have $N\le(2\delta/c)N'$, hence $G_g\le C_\delta+(3\delta/c)N$. Dividing by $N$ and letting $\varepsilon\to0$, then $\delta\to0$, gives $G_g/N\to0$. Since $G/I=G_g/(\gamma N)$, we get
\[
\frac EQ=\omega+\frac{G}{3\omega I}\to\omega_{\min}<1 .
\]
Thus $E=Q$ has exactly one solution, and it lies in $(\omega_{\min},\omega_c)$. It is smooth in $\gamma$, because $(E/Q)'\ne0$ there.

\emph{Monotonicity in $\gamma$.} At fixed $\mu$, $\omega=\sqrt{1-\mu/\gamma}$ increases with $\gamma$, and so does $(1+\omega)\theta(\mu)$. By (2.9), if $E\le Q$ at $(\mu,\gamma)$, then $E<Q$ at $(\mu,\gamma')$ for $\gamma'>\gamma$. Hence $\mu_{\mathrm{abs}}(\gamma)=\gamma(1-\omega_{\mathrm{abs}}^2)$ decreases strictly, and $\omega_{\mathrm{abs}}^2=1-\mu_{\mathrm{abs}}/\gamma$ increases strictly.
\end{proof}
```

Solving $(1+\omega)\theta=1$ for $\gamma$ gives the explicit form of the two curves in terms of the single profile curve:

$$
\gamma_c(\mu)=\mu+\frac{N(\mu)}{2N'(\mu)},\qquad \gamma_{\mathrm{abs}}(\mu)=\frac{\mu\,\theta(\mu)^2}{2\theta(\mu)-1} . \tag{2.10}
$$

The figure below plots this single profile curve together with the resulting branches of energy per charge at unit coupling.

![Left: the function $N(\mu)$, coloured by the condition (A), (B) or (C) that the certificate uses. Right: the energy per charge against the charge at $\gamma=1$. The two branches meet in a cusp at the least charge, and the lower branch crosses $E=Q$ once. \label{fig.charge}](figures/fig2_charge.png)

<!-- audio-description
Two panels. On the left a curve on a logarithmic scale falls quickly from infinity at mu equal to zero, has one minimum near mu equal to 0.10, and rises to infinity at mu equal to three quarters. On the right, energy divided by charge has two branches that start at one sharp tip at the least charge. The upper branch tends down to one. The lower branch crosses one and keeps falling.
-->

Figure \ref{fig.charge} illustrates both halves of this reduction. On the left, the single curve $N(\mu)$ shows how the three certificate conditions cover the interval $(0,3/4)$ in order; on the right, the cusp displays the meeting of the stable and unstable branches at the least charge and the unique crossing of $E=Q$ along the stable branch.

# From the signs to stability {#sec.stab}

In this section $\gamma>3/4$ and $\omega_{\min}<\omega<1$ are fixed, $f=f_\omega$ and $I=\int f^2$. The first input is the index.

```{=latex}
\begin{lemma}[Index]\label{lem.index}
Suppose that on radial functions $L_+$ has exactly one negative eigenvalue and does not have the eigenvalue $0$. Then $L_+$ has exactly one negative eigenvalue on $L^2(\mathbb R^3)$, and $\ker L_+$ is spanned by $\partial_1f,\partial_2f,\partial_3f$. Moreover $L_-\ge0$ with $\ker L_-=\mathrm{span}\{f\}$.
\end{lemma}
```

<!-- statement
id: lem-index
label: PROVED
-->

```{=latex}
\begin{proof}
Decompose in spherical harmonics. In the sector $\ell=1$ the function $f'$ satisfies $L_+(f'(r)Y_1)=0$ and has no zero for $r>0$, since a positive solution that tends to $0$ is strictly decreasing. So $0$ is the lowest eigenvalue in this sector, and it is simple there. In the sectors $\ell\ge2$ the operator is larger by the positive potential $(\ell(\ell+1)-2)/r^2$, so it is positive. The claim on $L_-$ follows from $L_-f=0$ and $f>0$.
\end{proof}
```

Write $\varphi=e^{i\omega t}(f+a+ib)$ with real $a,b$. The linearized equation is

$$
\ddot a-2\omega\dot b+L_+a=0,\qquad \ddot b+2\omega\dot a+L_-b=0 . \tag{3.1}
$$

Let $\Pi_f$ be the orthogonal projection onto $f$ in $L^2$, and

$$
A_0=L_++4\omega^2\Pi_f . \tag{3.2}
$$

```{=latex}
\begin{lemma}[Reduced operator]\label{lem.reduced}
On radial functions, $A_0$ is positive definite if $Q'(\omega)<0$, and has exactly one negative eigenvalue if $Q'(\omega)>0$.
\end{lemma}
```

<!-- statement
id: lem-reduced
label: PROVED
-->

```{=latex}
\begin{proof}
Differentiating (1.2) in $\omega$ gives $L_+\partial_\omega f=2\omega f$. Hence $\langle L_+^{-1}f,f\rangle=I'(\omega)/(4\omega)$. Consider $L_++s\Pi_f$ on radial functions for $0\le s\le4\omega^2$. It has the eigenvalue $0$ if and only if
\[
1+\frac sI\langle L_+^{-1}f,f\rangle=1+\frac{sI'}{4\omega I}=0 .
\]
The left side is affine in $s$, equals $1$ at $s=0$, and equals $(I+\omega I')/I=Q'/I$ at $s=4\omega^2$. The eigenvalues are nondecreasing in $s$. The essential spectrum starts at $1-\omega^2>0$. At $s=0$ there is exactly one negative eigenvalue. If $Q'>0$ the affine function has no zero, and the negative eigenvalue remains. If $Q'<0$ it has exactly one zero $s_0$, the kernel at $s_0$ is one-dimensional, and the eigenvalue crosses $0$ there, since the derivative of the eigenvalue in $s$ is $\langle f,v\rangle^2/I$ for the normalized kernel vector $v$. This is not zero, because $\langle f,v\rangle=0$ would give $L_+v=0$. So $A_0$ is positive definite.
\end{proof}
```

```{=latex}
\begin{lemma}[Growing mode]\label{lem.grow}
If $Q'(\omega)>0$, then (3.1) has a radial solution $e^{\lambda t}(a,b)$ with $\lambda>0$.
\end{lemma}
```

<!-- statement
id: lem-grow
label: PROVED
-->

```{=latex}
\begin{proof}
For $\lambda>0$ eliminate $b=-2\omega\lambda(L_-+\lambda^2)^{-1}a$. The mode equation is $A_\lambda a=0$ with
\[
A_\lambda=L_++\lambda^2+4\omega^2\lambda^2(L_-+\lambda^2)^{-1} .
\]
This is a norm-resolvent continuous family of self-adjoint operators on radial functions, and its essential spectrum lies in $[1-\omega^2,\infty)$. As $\lambda\to0$, $\lambda^2(L_-+\lambda^2)^{-1}\to\Pi_f$ strongly. By Lemma \ref{lem.reduced} there is a radial $a$ in the domain of $L_+$ with $\langle A_0a,a\rangle<0$, so the lowest eigenvalue of $A_\lambda$ is negative for small $\lambda$. For large $\lambda$ the operator is positive, because $L_+$ is bounded below. So the lowest eigenvalue is zero for some $\lambda>0$.
\end{proof}
```

```{=latex}
\begin{lemma}[No growing mode]\label{lem.nogrow}
If $Q'(\omega)<0$, then (3.1) has no solution $e^{\lambda t}(a,b)$ in $H^1\times H^1$ with $\mathrm{Re}\,\lambda>0$, except zero.
\end{lemma}
```

<!-- statement
id: lem-nogrow
label: PROVED
-->

```{=latex}
\begin{proof}
Take the real part of such a solution. The quantities
\[
2H=\|\dot a\|^2+\|\dot b\|^2+\langle L_+a,a\rangle+\langle L_-b,b\rangle,\qquad
\ell=\langle f,\dot b+2\omega a\rangle
\]
are conserved by (3.1), and they tend to $0$ as $t\to-\infty$. So both vanish. From $\ell=0$ we get $\langle f,\dot b\rangle=-2\omega\langle f,a\rangle$, and by Cauchy-Schwarz $\|\dot b\|^2\ge4\omega^2\langle f,a\rangle^2/I=4\omega^2\langle\Pi_fa,a\rangle$. Hence
\[
0=2H\ge\|\dot a\|^2+\langle A_0a,a\rangle+\langle L_-b,b\rangle .
\]
Here $\langle A_0a,a\rangle\ge0$: on the radial part by Lemma \ref{lem.reduced}, and on the other sectors, which are orthogonal to $f$, because $L_+\ge0$ there. So $\dot a=0$, and since $a$ is a growing exponential or zero, $a=0$. Also $\langle L_-b,b\rangle=0$, so $b$ is a multiple of $f$ for all $t$, and $\langle f,\dot b\rangle=0$ gives $\dot b=0$ and $b=0$.
\end{proof}
```

```{=latex}
\begin{lemma}[Orbital stability and instability]\label{lem.orb}
Assume the conclusion of Lemma \ref{lem.index}. If $Q'(\omega)<0$ the Q-ball is orbitally stable in $H^1\times L^2$. If $Q'(\omega)>0$ it is orbitally unstable.
\end{lemma}
```

<!-- statement
id: lem-orb
label: PROVED
-->

```{=latex}
\begin{proof}
\emph{Stability.} Write a nearby state as $\varphi=f+a+ib$, $\partial_t\varphi=i\omega f+p+iq$. The second variation of $E-\omega Q$ at the Q-ball is
\[
\tfrac12\big(\langle L_+a,a\rangle+\langle L_-b,b\rangle+\|p+\omega b\|^2+\|q-\omega a\|^2\big),
\]
and the linearized constraint of fixed charge is $\langle f,q+\omega a\rangle=0$. With $\rho=q-\omega a$ the constraint reads $\langle f,\rho\rangle=-2\omega\langle f,a\rangle$, so $\|\rho\|^2\ge4\omega^2\langle\Pi_fa,a\rangle$ as before. The second variation is thus at least $\frac12(\langle A_0a,a\rangle+\langle L_-b,b\rangle+\|p+\omega b\|^2)$ on the constraint. By Lemmas \ref{lem.index} and \ref{lem.reduced}, $A_0\ge0$ with kernel $\mathrm{span}\{\partial_jf\}$, $L_-\ge0$ with kernel $\mathrm{span}\{f\}$, and both have a spectral gap. A small part of $\|\rho\|^2$ can be kept, because $A_0-\eta\,\Pi_f$ still has these properties for small $\eta>0$. So the second variation is coercive in $H^1\times L^2$ on the constraint, modulo the translations and the phase. The nonlinear terms are controlled in $H^1$, since $H^1(\mathbb R^3)\subset L^6$. The standard argument with the conserved quantities $E$ and $Q$ then gives orbital stability [GSS87].

\emph{Instability.} In the space of radial functions the only symmetry is the phase, the energy operator has exactly one negative direction, and its kernel is generated by the phase. The function $d(\omega)=E-\omega Q$ has $d''=-Q'<0$. These are the hypotheses of the instability theorem of [GSS87], see also [SS85]. For the radial Klein-Gordon equation the energy space is $H^1\times L^2$, and its dual is $H^{-1}\times L^2$. The symplectic operator is closed, densely defined and onto from the dual space to the energy space, and its inverse $(u,v)\mapsto(-v,u)$ is bounded from the energy space to the dual space. This is the setting of [SS85] and [GSS87]. So the Q-ball is unstable under radial perturbations, and a fortiori in the full space.
\end{proof}
```

The nonlinear equation is energy critical in three dimensions, with a repulsive leading term. For its solution theory in the energy space we refer to [Gri90, SS98]. The coercivity (2.2) of the energy bounds the $H^1\times L^2$ norm of a solution at all times of existence.


# The certificate for $0\le\mu\le0.7311$ {#sec.cert}

This section proves (A), (B) and (C) of (2.6) on $[0,0.7311]$ together with the spectral hypothesis of Lemma \ref{lem.index}. The interval is covered by 15672 small boxes. On each box a program encloses the profile, its two $\mu$-derivatives and the spectrum, for all $\mu$ in the box at once. In this section $\|v\|=(\int_0^\infty v^2r^2dr)^{1/2}$ is the radial norm, all functions are radial, and $h$ is the positive solution of (2.4).

## Arithmetic {#sec.arith}

All numbers are binary64 intervals. An interval $[a,b]$ is stored as the pair $(-a,b)$, and the processor is set to round upward by the instruction `ldmxcsr`. Then every sum and product gives an upper bound of $-a$ and of $b$, so the stored interval contains the exact result. Only the operations $+,-,\times,/$ are used. Square roots are found by Newton steps and accepted after a rounded multiplication confirms the bound. No fused operation, no hardware square root and no library function occurs.

The approximate profile is found in ordinary rounding. This part needs no error control, because the rigorous part checks the result afterwards.

## The approximate profile {#sec.approx}

Let $[\mu_-,\mu_+]$ be a box with centre $\mu_m$ and half-width $S$, and put $d=(\mu-\mu_m)/S\in[-1,1]$. The approximate profile is

$$
\tilde h(r)=\sum_{k=0}^{3}d^k\,\tilde h_k(r). \tag{4.1}
$$

On $[0,R]$ each function $\tilde h_k$ is a polynomial of degree 11 on every element of a mesh with at most 163 elements. It is given by its value and first five derivatives at the nodes, so $\tilde h_k$ is five times continuously differentiable. For $r\ge R$ we use the tail

$$
r\,\tilde h_k(r)=(\alpha_k+\beta_kx)e^{-x},\qquad x=r-R . \tag{4.2}
$$

The two parts are joined so that $r\tilde h$ and its first derivative are continuous. Thus $\tilde h$ lies in $H^2(\mathbb R^3)$. The residual is

$$
F=-\Delta\tilde h+\tilde h-2\tilde h^3+\mu\tilde h^5 . \tag{4.3}
$$

On each element $rF$ is a polynomial in the local variable and in $d$. The program expands it with interval coefficients and bounds it by sums of absolute values. In the tail, $-\Delta$ and $1$ cancel except for a term $2|\beta_k|e^{-x}$. The cubic and quintic terms are bounded with $(1+x)^3e^{-2x}<\frac32$ and $(1+x)^5e^{-4x}<\frac32$. The result is three numbers with

$$
\|F\|\le\rho,\qquad \|\partial_\mu F\|\le\rho_1,\qquad \|\partial_\mu^2F\|\le\rho_2 \tag{4.4}
$$

for every $\mu$ in the box.

## The spectrum of the approximate operator {#sec.spec}

Let $\tilde L=-\Delta+1+\tilde V$ with $\tilde V=-6\tilde h^2+5\mu\tilde h^4$.

```{=latex}
\begin{lemma}[The negative eigenvalue]\label{lem.neg}
Let $\psi=\tilde h'$, $\psi_0=\|\psi/r\|$, $\psi_2=\|\psi\|$ and $\rho_f=\|\tilde h-2\tilde h^3+\mu\tilde h^5\|$. If $2\psi_0^2>\rho(\rho+\rho_f)$, then the lowest radial eigenvalue of $\tilde L$ satisfies
\[
\lambda_1(\tilde L)\le-\frac{2\psi_0^2-\rho(\rho+\rho_f)}{\psi_2^2}<0 .
\]
\end{lemma}
```

<!-- statement
id: lem-neg
label: PROVED
-->

```{=latex}
\begin{proof}
Differentiate (4.3) in $r$. This gives $\tilde L\psi=-2\psi/r^2+F'$, and therefore $\langle\psi,\tilde L\psi\rangle=-2\psi_0^2+\langle\tilde h',F'\rangle$. An integration by parts gives $\langle\tilde h',F'\rangle=-\langle\Delta\tilde h,F\rangle$. By (4.3), $\Delta\tilde h=\tilde h-2\tilde h^3+\mu\tilde h^5-F$, so $\|\Delta\tilde h\|\le\rho_f+\rho$. The claim is the Rayleigh quotient of $\psi$.
\end{proof}
```

```{=latex}
\begin{lemma}[The rest of the spectrum]\label{lem.gap}
Let $r_1>0$ and let $y>0$ be a function on $(0,r_1)\cup(r_1,\infty)$ that is continuous and piecewise $C^2$ on each of the two parts, whose derivative does not jump upward, and which satisfies $\tilde Ly\ge\Lambda y$ between the jumps. Then $\tilde L$ has at most one radial eigenvalue below $\Lambda$, and no other radial spectrum below $\Lambda$.
\end{lemma}
```

<!-- statement
id: lem-gap
label: PROVED
-->

```{=latex}
\begin{proof}
Let $\varphi$ be a radial test function that vanishes at $r_1$ and has compact support away from $r_1$ and $0$. Write $\varphi=y\eta$. An integration by parts gives
\[
\langle\varphi,\tilde L\varphi\rangle=\int y^2(\eta')^2r^2dr+\int y\eta^2(\tilde Ly)\,r^2dr+\sum_j\big(-[y']_j\big)\,y\eta^2r^2\Big|_{r_j}\ge\Lambda\|\varphi\|^2 ,
\]
where $[y']_j\le0$ are the jumps. Such functions are dense, in the form norm, in the radial functions that vanish at $r_1$. That space has codimension one in the form domain. By the min-max principle the second min-max value of $\tilde L$ is at least $\Lambda$.
\end{proof}
```

The program builds $y$ as follows. On the first element $y=1-br^2$, with $6b\ge\max(-\tilde V)-1+\Lambda$. After that $ry$ is a polynomial of degree at most 11 on each element, found from an approximate solution of $\tilde Ly=\Lambda'y$ with $\Lambda'$ slightly above $\Lambda$. In the tail $ry$ is a multiple of $e^{-\kappa x}$. The program checks positivity, the inequality $\tilde Ly\ge\Lambda y$ and the signs of the jumps with intervals. The variation of $\tilde V$ over the box is bounded and subtracted. The value $\Lambda=\frac34$ is reached on every box.

## From the approximate to the exact profile {#sec.nk}

```{=latex}
\begin{lemma}[Sup bound]\label{lem.sup}
Every radial $v\in H^2(\mathbb R^3)$ satisfies $\|v\|_\infty\le\frac1{\sqrt2}\|(1-\Delta)v\|$.
\end{lemma}
```

<!-- statement
id: lem-sup
label: PROVED
-->

```{=latex}
\begin{proof}
The Green function of $1-\Delta$ is $e^{-|x|}/(4\pi|x|)$, and its norm in $L^2(\mathbb R^3)$ is $(8\pi)^{-1/2}$. The norm of a radial function in $L^2(\mathbb R^3)$ is $\sqrt{4\pi}$ times the radial norm. The Cauchy-Schwarz inequality gives the factor $\sqrt{4\pi/(8\pi)}$.
\end{proof}
```

Let $A_0\ge\|\tilde h\|_\infty$, let $V_*\ge\|\tilde V\|_\infty$, and let $\lambda$ be the smaller of $\frac34$ and the lower bound of $|\lambda_1(\tilde L)|$. Put $K=1+V_*/\lambda$. For $c>0$ define

$$
\ell(c)=C_1c+C_2c^2+20\mu A_0c^3+5\mu c^4, \tag{4.5}
$$

$$
C_1=\max(12A_0,20\mu A_0^3),\qquad C_2=6+30\mu A_0^2 . \tag{4.6}
$$

```{=latex}
\begin{lemma}[Existence near the approximation]\label{lem.nk}
Assume $\lambda_1(\tilde L)<0$, and that the rest of the radial spectrum of $\tilde L$ lies in $[\frac34,\infty)$. Put $s=2K\rho$, $c=s/\sqrt2$, and assume $K\ell(c)\le\frac12$. Then (2.4) has exactly one radial solution $h$ with $\|(1-\Delta)(h-\tilde h)\|\le s$. It satisfies
\[
\|h-\tilde h\|_\infty\le c,\qquad \|h-\tilde h\|\le\frac{\rho}{\lambda-\ell(c)},\qquad \|V-\tilde V\|_\infty\le\ell(c).
\]
\end{lemma}
```

<!-- statement
id: lem-nk
label: PROVED
-->

```{=latex}
\begin{proof}
On radial functions $\|\tilde L^{-1}\|\le1/\lambda$. If $\tilde Lu=f$, then $(1-\Delta)u=f-\tilde Vu$, so $\|(1-\Delta)u\|\le K\|f\|$. The function $h=\tilde h+v$ solves (2.4) if and only if
\[
v=T(v)=-\tilde L^{-1}(F+\mathcal R(v)),\qquad
\mathcal R(v)=(10\mu\tilde h^3-6\tilde h)v^2+(10\mu\tilde h^2-2)v^3+5\mu\tilde hv^4+\mu v^5 .
\]
The derivative $\mathcal R'(v)$ is a function that equals the difference of the potentials of $\tilde h+v$ and $\tilde h$:
\[
\mathcal R'(v)=-12\tilde hv-6v^2+5\mu\big(4\tilde h^3v+6\tilde h^2v^2+4\tilde hv^3+v^4\big).
\]
If $\|v\|_\infty\le c$ then $|\mathcal R'(v)|\le\ell(c)$. For the first term this uses that $-12\tilde h$ and $20\mu\tilde h^3$ have opposite signs for every real $\tilde h$, since $\mu\ge0$. On the ball $\|(1-\Delta)v\|\le s$ we have $\|v\|_\infty\le c$ by Lemma \ref{lem.sup}, hence $\|\mathcal R(v)\|\le\ell(c)\|v\|\le\ell(c)s$. So $\|(1-\Delta)T(v)\|\le K\rho+K\ell(c)s\le s$, and $T$ is a contraction with factor at most $\frac12$. For the fixed point, $\|v\|\le(\rho+\ell(c)\|v\|)/\lambda$, which is the second bound.
\end{proof}
```

The numbers $\lambda$ and $\rho$ hold for all $\mu$ in the box, so the lemma applies to each of these $\mu$. The program also proves that $h$ is positive. It checks $\tilde h>c$ up to some radius $r_*$, and $2h^2<1$ for $r\ge r_*$. Beyond $r_*$ the function $h$ solves $-\Delta h+(1-2h^2+\mu h^4)h=0$ with a positive potential, it is positive at $r_*$ and it tends to zero. The maximum principle gives $h>0$ there as well.

**The exact spectrum.** By Lemma \ref{lem.nk} the operators $L$ and $\tilde L$ differ by a bounded potential of size at most $\ell(c)$. The sweeps give $\ell(c)<10^{-3}$ on every box, and $\ell(c)<\lambda$. By the min-max principle $L$ has exactly one negative radial eigenvalue, it is simple, and the rest of the radial spectrum lies in $[0.749,\infty)$.

## The three sign conditions on a box {#sec.signs}

The two linear equations (2.7) are solved in the same way. The $\mu$-derivatives $\tilde p=\partial_\mu\tilde h$ and $\tilde q=\partial_\mu^2\tilde h$ of (4.1) solve them up to the errors $\partial_\mu F$ and $\partial_\mu^2F$. Put $\lambda_h=\lambda-\ell(c)$. The difference of the exact and the approximate equation gives

$$
\|p-\tilde p\|\le\frac{\rho_1+e_1}{\lambda_h},\qquad \|q-\tilde q\|\le\frac{\rho_2+e_2}{\lambda_h}. \tag{4.7}
$$

Here $e_1$ and $e_2$ bound the changes of the coefficients and of the right sides in (2.7) when $\tilde h$ is replaced by $h$. They are sums of products of $\|h-\tilde h\|$, $\|p-\tilde p\|$ and sup norms of known functions. The integrals $P$, $P'$, $P''$ and $B$ of (2.5) and (2.7) are then integrals of piecewise polynomials plus tails, with an error from (4.7) and the Cauchy-Schwarz inequality.

On each box the program proves one of the three inequalities (2.6). The order along the curve is (A), then (B), then (C), and the program stops with an error if this order is broken. Table \ref{tab.sweep} shows the three runs.

| Range of $\mu$ | Boxes | (A), (B), (C) | Lower bound of $\lvert\lambda_1\rvert$ | Largest $c\sqrt2$ | Largest $K$ |
|:------------|:-----|:----------------|:--------|:---------|:-----|
| $[0,\,0.4]$ | 2824 | 872, 136, 1816 | 0.53020 | $1.19\cdot10^{-8}$ | 76.5 |
| $[0.4,\,0.70]$ | 5070 | 0, 0, 5070 | 0.0086535 | $1.20\cdot10^{-6}$ | 445.3 |
| $[0.70,\,0.7311]$ | 7778 | 0, 0, 7778 | 0.0012512 | $9.59\cdot10^{-6}$ | 2646 |

: The three sweeps. The column $c\sqrt2$ is the radius $s$ of Lemma \ref{lem.nk}. Neighbouring boxes share an end point. \label{tab.sweep}

Together, the three certified sweeps cover $[0, 0.7311]$ without gaps and establish the following proposition.

```{=latex}
\begin{proposition}[Certified range]\label{prop.cert}
For every $\mu\in[0,0.7311]$ equation (2.4) has exactly one positive radial solution $h$ in $H^1$. On radial functions $L$ has exactly one negative eigenvalue, it is simple, and the rest of the spectrum lies in $[0.749,\infty)$. There are $0<\mu_1<\mu_2<0.7311$ such that (A) holds on $(0,\mu_1]$, (B) on $[\mu_1,\mu_2]$ and (C) on $[\mu_2,0.7311]$.
\end{proposition}
```

<!-- statement
id: prop-cert
label: PROVED
certificate: [results/sweep_1.txt, results/sweep_2.txt, results/sweep_3.txt]
-->

```{=latex}
\begin{proof}
Uniqueness is known: for $\mu>0$ from [ST00], see also [KOPV17], [LRN20], and for $\mu=0$ from [Cof72]. So the solution found on a box is the ground state. Two boxes that share an end point describe the same function there, and $P$, $B$ and their derivatives are the same on both sides. The boxes form one chain from $0$ to $0.7311$, and the signs are those printed by the program.
\end{proof}
```

At $\mu=0$ the equation is the cubic equation, and the certificate gives $P(0)=0.7518977\ldots>0$. This is used for the limit $\omega\to1$.

# The thin-wall region {#sec.thin}

As $\mu\to\frac34$ the profile becomes a ball of radius about $0.866/\varepsilon$ with a thin wall, where $\varepsilon=\frac34-\mu$. The eigenvalue $\lambda_1$ tends to zero and boxes become too small. We treat $0<\varepsilon\le0.019$ by hand estimates in the variables of (2.1). A second small program checks the few inequalities in one or two variables that remain.

```{=latex}
\begin{proposition}[Thin wall]\label{prop.thin}
Let $0<\varepsilon\le0.019$ and $\mu=\frac34-\varepsilon$. On radial functions the operator $\mathcal L=-\Delta+\mu-6g^2+5g^4$ has exactly one negative eigenvalue, it is simple, and the rest of its spectrum lies in $[\frac9{20},\infty)$. Moreover
\[
2\varepsilon\,\frac{N'(\mu)}{N(\mu)}\ge1.186 .
\]
\end{proposition}
```

<!-- statement
id: prop-thin
label: PROVED
certificate: [results/thinwall.txt]
-->

The proof of Proposition \ref{prop.thin} occupies the remainder of this section.

## Energy of the profile {#sec.wall}

Put $u=g^2$, $u_0=g(0)^2$ and

$$
2W=\mu g^2-g^4+\tfrac13g^6=u\Big[\tfrac13\big(\tfrac32-u\big)^2-\varepsilon\Big],\qquad \mathcal E=\tfrac12(g')^2-W(g). \tag{5.1}
$$

Equation (2.1) reads $g''+\frac2rg'=W'(g)$. Hence $\mathcal E'=-2(g')^2/r\le0$, and $\mathcal E\to0$ at infinity. So

$$
0\le\mathcal E\le\mathcal E(0)=-W(g(0))\le E_0:=\tfrac12\varepsilon\big(\tfrac32+\varepsilon\big). \tag{5.2}
$$

From $W(g(0))\le0$ and from $W'(g(0))\le0$ at the maximum we get

$$
\tfrac32-\sqrt{3\varepsilon}\le u_0\le1+\sqrt{\tfrac14+\varepsilon}\le\tfrac32+\varepsilon . \tag{5.3}
$$

## The second eigenvalue {#sec.wallgap}

For a function $\varphi=\Phi(g)$ the identities above give

$$
\mathcal L\varphi=-2(W+\mathcal E)\Phi''-W'\Phi'+W''\Phi . \tag{5.4}
$$

We choose two functions, one on each side of the sphere where $u=\frac{21}{32}$:

$$
\Phi=\begin{cases}g^{1/2}\,(58-60u-41u^2),&u<\frac{21}{32},\\[5pt] 50+60x-60x^2,\quad x=u-1,&u>\frac{21}{32}.\end{cases} \tag{5.5}
$$

Both are positive in their regions. The expression $\mathcal L\varphi-\frac9{20}\varphi$, divided by the common power of $g$, is a polynomial in $u$ that is affine in $\varepsilon$ and affine in $\mathcal E$ separately. It is therefore enough to check its sign at the four corners of the rectangle given by $\varepsilon\in[0,0.019]$ and (5.2). The program does this on small cells in $u$ and finds that it is positive, with minimum at least $0.418$. The profile $g$ decreases strictly, so $u=\frac{21}{32}$ holds on one sphere only. The argument of Lemma \ref{lem.gap} gives at most one radial eigenvalue below $\frac9{20}$. Differentiating (2.1) gives

$$
\mathcal Lg'=-\frac{2}{r^2}g',\qquad \langle g',\mathcal Lg'\rangle<0, \tag{5.6}
$$

so there is exactly one, and it is negative.

## A lower bound for $N'$ {#sec.walln}

Let $\dot g=\partial_\mu g$. Then $\mathcal L\dot g=-g$ and $N'=2\langle g,\dot g\rangle=-2\langle g,\mathcal L^{-1}g\rangle$, with inner products over $\mathbb R^3$. For any radial $t\in H^2$ put $R_t=g-\mathcal Lt$. Expanding gives the identity

$$
N'=-4\langle g,t\rangle+2\langle t,\mathcal Lt\rangle-2\langle R_t,\mathcal L^{-1}R_t\rangle . \tag{5.7}
$$

The negative eigenvalue of $\mathcal L^{-1}$ only helps, so the last term is at least $-\frac{40}{9}\|R_t\|^2$. We take $t=\kappa g'$ and use the one-dimensional integrals

$$
J_1=\int_0^\infty g^2r\,dr,\quad J_2=\int_0^\infty g^2r^2dr,\quad \sigma=\int_0^\infty(g')^2dr,\quad \tau=\int_0^\infty\frac{(g')^2}{r^2}dr . \tag{5.8}
$$

Then $\langle g,t\rangle=-4\pi\kappa J_1$, $\langle t,\mathcal Lt\rangle=-8\pi\kappa^2\sigma$ and $\|R_t\|^2\le N+16\pi\kappa^2\tau$. In the last bound the cross term $4\kappa\langle g,g'/r^2\rangle=-8\pi\kappa g(0)^2$ is negative and has been dropped. With $\kappa=J_1/(2\sigma)$ and $N=4\pi J_2$ this gives

$$
2\varepsilon\frac{N'}{N}\ge\frac{2\varepsilon X}{\sigma}\Big(1-\frac{40\,\tau}{9\,\sigma}\Big)-\frac{80}{9}\varepsilon,\qquad X=\frac{J_1^2}{J_2}. \tag{5.9}
$$

It remains to bound $X$ from below and $\sigma$, $\tau$ from above.

**Upper bounds.** By (5.2), $|g'|\le\sqrt{2W+2E_0}$, hence $\sigma\le\int_0^{g(0)}\sqrt{2W+2E_0}\,dg$. For $r\ge1$ we use $\int_1^\infty(g')^2r^{-2}dr\le\int_1^\infty(g')^2r^{-1}dr\le\frac12E_0$. For $r\le1$ we have $|g'|\le\frac13Mr$, where $M$ bounds $|W'(g)|$ for $1.1\le u\le u_0$. This is consistent, because then $g\ge g(0)-\frac M6$ on $[0,1]$, and the program checks $(g(0)-\frac M6)^2>1.1$. So $\tau\le\frac19M^2+\frac12E_0$.

**Radii.** Let $\varrho(s)$ be the radius at which $g^2=s$, and put $s_*=\frac{35}{32}$, $s'=\frac18$. From $E_0\ge\int_0^{\varrho(s')}2(g')^2r^{-1}dr$ and $|g'|\ge\sqrt{2W}$ we get

$$
\varrho(s')\ge\frac{2\sigma'}{E_0},\qquad \sigma'=\frac12\int_{s'}^{3/2-\sqrt{3\varepsilon}}\sqrt{\tfrac13(\tfrac32-v)^2-\varepsilon}\;dv . \tag{5.10}
$$

The same inequality for $g'$ shows that for $s<s_*$

$$
\varrho(s)-\varrho(s_*)\le D(s):=\int_s^{s_*}\frac{dv}{2v\sqrt{\frac13(\frac32-v)^2-\varepsilon}} . \tag{5.11}
$$

Hence $\varrho(s_*)\ge r_*:=2\sigma'/E_0-D(s')$. Now $J_1\ge\frac12s_*\varrho(s_*)^2$ and $J_2=\frac13\int_0^{u_0}\varrho(s)^3ds$. We insert (5.11) for $s<s_*$ and $\varrho(s)\le\varrho(s_*)$ for $s>s_*$. The quotient increases with $\varrho(s_*)$, so

$$
X\ge\frac{\frac34s_*^2\,r_*}{(u_0-s_*)+\int_0^{s_*}\big(1+D(s)/r_*\big)^3ds} . \tag{5.12}
$$

The singular part $s<s'$ is integrated with $\int_0^{s'}\ln^k(s'/s)\,ds=k!\,s'$.

**Result.** All bounds are monotone in $\varepsilon$ or are taken as intervals. The program covers $(0,0.019]$ by 19 cells of width $0.001$ and evaluates (5.9) with (5.10) to (5.12). The lower bound falls from $2.200$ on the first cell to $1.186$ on the last cell. This proves Proposition \ref{prop.thin}. The bound is far from sharp, since the true value tends to $6$ as $\varepsilon\to0$, but only a value above $1$ is needed.

# Proofs of the theorems {#sec.proofs}

Since $0.75-0.7311=0.0189<0.019$, Propositions \ref{prop.cert} and \ref{prop.thin} together cover all $\mu\in(0,\frac34)$. By (2.6) and the bound $1.186>1$, condition (C) holds on $[\mu_2,\frac34)$. So the hypotheses of Lemma \ref{lem.abc} are proved, and those of Lemma \ref{lem.eq} hold with $c=1.186$. The hypothesis of Lemma \ref{lem.index} holds for every Q-ball, because $L_+$ in the variables of (1.2) equals $(1-\omega^2)L$ after the scaling of Section \ref{sec.rescaled}, and equals $\gamma^{-1}\mathcal L$ after the scaling of Section \ref{sec.profile}.

```{=latex}
\begin{proof}[Proof of Theorem \ref{thm.turn}]
Fix $\gamma>3/4$. The map $\omega\mapsto\mu=\gamma(1-\omega^2)$ is a decreasing bijection from $(\omega_{\min},1)$ to $(0,\frac34)$, and $dQ/d\omega=-\gamma^{1/2}h_\gamma(\mu)$ by (2.3). By Lemma \ref{lem.abc}, $h_\gamma$ has exactly one zero $\mu_c(\gamma)$. This gives $\omega_c$ and the signs. At $\omega_c$,
\[
\frac{d^2Q}{d\omega^2}=2\gamma^{3/2}\omega_c\,h_\gamma'(\mu_c)>0 .
\]
As $\omega\to1$ we have $N=4\pi\mu^{-1/2}P(\mu)\to\infty$, because $P(0)>0$. As $\omega\to\omega_{\min}$ we have $N'/N\ge1.186/(2\varepsilon)$, so $N\to\infty$. Hence $Q\to\infty$ at both ends, and the count of Q-balls of a given charge follows from the strict monotonicity on the two sides.

By Lemma \ref{lem.abc}, $\gamma(1-\omega_c^2)=\mu_c(\gamma)$ is smooth and strictly decreasing. Then $\omega_c^2=1-\mu_c(\gamma)/\gamma$ is smooth and strictly increasing. The program \texttt{bracket} evaluates the rescaled criterion at the binary64 ends of its intervals, which are listed in the file \texttt{results/brackets.txt}. The upper end for $\gamma=\frac34$ is below $0.1188818$, and there $h_{3/4}>0$. So $\mu_c(\gamma)<\mu_c(\frac34)<0.1188818$. The lower end for $\mu_0$ is above $0.1021811$, and there $N'<0$. So $\mu_0>0.1021811$, and $\mu_c(\gamma)>\mu_0$. Finally $\omega_c^2>1-\frac43\mu_c(\frac34)$ gives $\omega_c>0.917328$.
\end{proof}
```

```{=latex}
\begin{proof}[Proof of Theorem \ref{thm.abs}]
Existence, uniqueness, the position below $\omega_c$, the signs and the monotonicity are Lemma \ref{lem.eq}. For the window we use that $E<Q$ is equivalent to $(1+\omega)\theta(\mu)>1$. The program works at the binary64 ends of its intervals. The upper end for $\gamma=\frac34$ is below $0.2486833$, and there it proves $(1+\omega)\theta>1$. At fixed $\mu$ the left side increases with $\gamma$, so $E<Q$ at this $\mu$ for all $\gamma>\frac34$, and $\mu_{\mathrm{abs}}(\gamma)<0.2486833$. The lower end for $\gamma=\infty$ is above $0.2189411$, and there it proves $2\theta<1$. Then $(1+\omega)\theta<1$ for all $\gamma$ at this $\mu$, so $\mu_{\mathrm{abs}}(\gamma)>0.2189411$. The bound for $\omega_{\mathrm{abs}}$ follows as before.
\end{proof}
```

```{=latex}
\begin{proof}[Proof of Theorem \ref{thm.stab}]
Propositions \ref{prop.cert} and \ref{prop.thin} give the radial spectrum with the two bounds stated in (1), after the scalings named above. Lemma \ref{lem.index} gives the spectrum on $L^2(\mathbb R^3)$ and the kernel. Theorem \ref{thm.turn} gives $Q'(\omega)<0$ for $\omega<\omega_c$ and $Q'(\omega)>0$ for $\omega>\omega_c$. Part (2) is then Lemmas \ref{lem.nogrow} and \ref{lem.orb}, and part (3) is Lemmas \ref{lem.grow} and \ref{lem.orb}.
\end{proof}
```

```{=latex}
\begin{proof}[Proof of Theorem \ref{thm.values}]
For each listed $\gamma$ the program proves opposite signs of the rescaled function $h_\gamma$, or of $(1+\omega)\theta-1$, at the two ends of an interval in $\mu$. By the uniqueness in Theorems \ref{thm.turn} and \ref{thm.abs} the zero lies between them. The interval for $\omega=\sqrt{1-\mu/\gamma}$ is computed with outward rounding.
\end{proof}
```

```{=latex}
\begin{proof}[Proof of Corollary \ref{cor.nls}]
If $g$ solves (2.1) with $\mu$, then $u(x)=g(x/2)/\sqrt2$ solves the equation of the corollary with $\nu=\mu/4$, and its mass is a constant times $N(\mu)$. By Lemma \ref{lem.abc} the function $N$ has exactly one critical point $\mu_0$, and it is a nondegenerate minimum. The bracket for $\mu_0$, divided by $4$, is the stated interval.
\end{proof}
```

# Certified values and checks {#sec.values}

Tables \ref{tab.main}, \ref{tab.abs} and \ref{tab.hex} belong to Theorem \ref{thm.values}. The value $\gamma=\frac34$ is the end point of the admissible range. It is not itself a Coleman potential of the class considered here, but it gives the universal windows. The last line is the limit $\gamma\to\infty$, where only $\gamma(1-\omega^2)$ has a limit.

: The turning point. The decimal end points are rounded outward, so each interval contains the exact value. \label{tab.main}

| $\gamma$ | $\gamma(1-\omega_c^2)$ | $\omega_c$ |
|:-----|:---------------------------|:-----------------------------|
| 0.75 | [0.11888168, 0.11888172] | [0.917328212, 0.917328234] |
| 0.8 | [0.11746922, 0.11746925] | [0.923668472, 0.923668483] |
| 0.9 | [0.11526744, 0.11526746] | [0.933769269, 0.933769279] |
| 1 | [0.11362696, 0.11362699] | [0.941473853, 0.941473862] |
| 1.5 | [0.10923487, 0.10923489] | [0.962900172, 0.962900178] |
| 2 | [0.10728478, 0.10728481] | [0.972809128, 0.972809132] |
| 5 | [0.10410369, 0.10410371] | [0.989534869, 0.989534872] |
| 10 | [0.10312449, 0.10312452] | [0.994830412, 0.994830413] |
| $\infty$ | [0.10218119, 0.10218122] | none |

Table \ref{tab.abs} lists the corresponding certified enclosures for the absolute stability frequency $\omega_{\mathrm{abs}}$, where the Q-ball energy equals that of free particles carrying the same charge. For every coupling, $\omega_{\mathrm{abs}}$ lies strictly below $\omega_c$ with a metastable window between them.

```{=latex}
\needspace{16\baselineskip}
```

: The absolute stability frequency, in the same form. \label{tab.abs}

| $\gamma$ | $\gamma(1-\omega_{\mathrm{abs}}^2)$ | $\omega_{\mathrm{abs}}$ |
|:-----|:---------------------------|:-----------------------------|
| 0.75 | [0.24868328, 0.24868329] | [0.817570966, 0.817570970] |
| 0.8 | [0.24599949, 0.24599950] | [0.832166229, 0.832166231] |
| 0.9 | [0.24189843, 0.24189844] | [0.855116342, 0.855116344] |
| 1 | [0.23890019, 0.23890021] | [0.872410338, 0.872410340] |
| 1.5 | [0.23107064, 0.23107065] | [0.919756980, 0.919756982] |
| 2 | [0.22767059, 0.22767061] | [0.941363213, 0.941363215] |
| 5 | [0.22220424, 0.22220425] | [0.977527058, 0.977527060] |
| 10 | [0.22053878, 0.22053879] | [0.988911584, 0.988911585] |
| $\infty$ | [0.21894111, 0.21894112] | none |

For direct machine verification without decimal rounding, Table \ref{tab.hex} records the exact hexadecimal binary64 end points of six representative enclosures taken directly from `results/brackets.txt`.

: Exact binary64 end points of six of the enclosures. The number after p is the power of two. \label{tab.hex}

| Value | $\gamma$ | Lower end | Upper end |
|:------|:-----|:--------------------|:--------------------|
| $\omega_c$ | 0.75 | `0x1.d5ac0b1ce19bap-1` | `0x1.d5ac0bd6edc81p-1` |
| $\omega_c$ | 1 | `0x1.e208dc64bb765p-1` | `0x1.e208dca8b5f6ep-1` |
| $\omega_c$ | 2 | `0x1.f21409bd1e4aep-1` | `0x1.f21409de03446p-1` |
| $\omega_{\mathrm{abs}}$ | 0.75 | `0x1.a298a9683855fp-1` | `0x1.a298a98250498p-1` |
| $\omega_{\mathrm{abs}}$ | 1 | `0x1.beac91618dadbp-1` | `0x1.beac916ab932ep-1` |
| $\omega_{\mathrm{abs}}$ | 2 | `0x1.e1fa5bf04db8ap-1` | `0x1.e1fa5bf48d81ap-1` |

Figure \ref{fig.profiles} shows four profiles at $\gamma=1$. Near $\omega=1$ the ball is low and wide. At smaller $\omega$ it has a flat interior and a wall.

![Four profiles $f(r)$ at $\gamma=1$: one on the unstable branch, one at the turning point $\omega_c$, one at $\omega_{\mathrm{abs}}$ where $E=Q$, and one with a wall. \label{fig.profiles}](figures/fig3_profiles.png)

<!-- audio-description
Four decreasing curves of the field against the radius. The curve for the largest frequency is the lowest at the centre and has a long tail. As the frequency falls the centre rises, and the curve for the smallest frequency has a flat top followed by a steep fall.
-->

Six checks support the certificate. None of them is an assumption of the proof.

1. **Compiler.** All outputs were computed twice, with the programs compiled at `-O0` and at `-O2`. The outputs are byte-identical.
2. **Instruction audit.** The machine code of both builds contains no fused multiply-add, no hardware square root, no x87 arithmetic and no call to a mathematical library.
3. **Independent integration.** A separate Python program with `mpmath` and integer arithmetic solves (2.4) and (2.7) by Taylor series and shooting, without any code from the certificate. It tests the enclosures of $P$, $P'$, $P''$ and $B$ at nine values of $\mu$, the signs at all bracket ends, and a random sample of 16 boxes. At the values $\mu\le0.6$ among the nine it also compares the two lowest radial eigenvalues of $L_+$ with finite differences. It made 2916 tests and found no violation.
4. **Thin wall.** The same program computes $2\varepsilon N'/N$ from the equation at four values of $\varepsilon$ in the thin-wall region. The results lie between $5.93$ and $5.98$, above the proved bound and close to the limit $6$. It also tests the pointwise inequality behind (5.5) at 2770 random points, with the derivatives taken numerically in high precision.
5. **Paired controls.** Six changed inputs or programs, among them a larger $\Lambda$, a longer thin-wall range, a missing Newton-Kantorovich condition and altered bracket files, must be rejected at a named test. Each one is paired with the unchanged version, which must pass the same test.
6. **Scan of the hypotheses.** A further program solves (2.4) by Chebyshev collocation and tests the lemmas and theorems at more than 1000 sample points, many of them placed at the edges of their hypotheses: $\mu$ near $0$ and $\frac34$, both sides of the switch at $\mu=0.7311$, frequencies just beside $\omega_c$, and trial functions close to equality. It also checks that the 15672 boxes join without a gap. No statement failed. A last program recomputes the printed decimals, including both critical values at the nine tabulated $\gamma$.

All six checks pass against the archived certificate transcripts without contradiction.

# Concluding remarks {#sec.concluding}

For the sextic Coleman potential $U=\frac12f^2-\frac12f^4+\frac\gamma6f^6$ in three dimensions, the full diagram of the ground state family is now a theorem for every $\gamma>\frac34$. The charge has one turning point $\omega_c$, the line $E=Q$ is crossed once at $\omega_{\mathrm{abs}}<\omega_c$, and the family splits into three parts. For $\omega_{\min}<\omega<\omega_{\mathrm{abs}}$ the Q-ball is orbitally stable and has less energy than free particles of the same charge. For $\omega_{\mathrm{abs}}<\omega<\omega_c$ it is orbitally stable but has more energy. For $\omega_c<\omega<1$ it is unstable, with a radial growing mode. The two boundaries are smooth increasing functions of $\gamma$, and they are enclosed in explicit intervals.

The proof uses that the two-parameter family is a scaling of one curve. This replaces a sweep of the plane of $\omega$ and $\gamma$ by a sweep of the single parameter $\mu$ and an estimate near the thin-wall limit.

The result has clear limits. It concerns the classical field with one complex scalar and this one potential. It covers the positive radial profiles, not the excited ones. Orbital stability is stability of the shape up to translation and phase, and it does not say that a perturbed Q-ball relaxes to another Q-ball. The words "less energy than free particles" compare classical energies. Quantum decay and gauge fields are not treated.

# Code and data {#sec.code}

The code and data are archived at https://github.com/mik-tf/coleman-qball-stability (DOI: 10.5281/zenodo.25643732).

The folder `code/` contains the two certificate programs `qball_cert.c` and `thinwall_cert.c` with the interval header `iv.h`, the replay script `replay.sh`, the full verification runner `run_all.sh`, and the independent checks `mpcheck.py`, `boundary_scan.py` and `numeric_audit.py`. The folder `results/` contains their outputs and `results/SHA256SUMS`, and `code/replay_record.txt` records the replay with the SHA-256 values of the outputs. The file `results/residual_risk_audit_2026-12-25.txt` records the paired controls, the scan and the audit of the decimals. The command `sh replay.sh <existing build directory>` rebuilds the programs at both optimization levels, audits the machine code, runs everything and compares the outputs; `sh run_all.sh <existing build directory>` additionally runs the paired controls, checks `results/SHA256SUMS`, and runs `mpcheck.py`. The replay takes about half an hour with two processes on a shared machine. The figures are made by `figures/make_figures.py`.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Sidney Coleman, whose introduction of Q-balls in *Q-balls*, Nucl. Phys. B **262** [Col85], is the starting point of the branch and the stability diagram proved here.

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic), Gemini (Google) and Grok (xAI) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, figures, literature search and drafting.

# References {#sec.references .unnumbered}

```{=latex}
\interlinepenalty=10000
```

**[AGL26]** M. Ayala, C. García-Azpeitia and J. P. Lessard, *Computer-assisted proofs of gap solitons in Bose-Einstein condensates*, J. Nonlinear Sci. **36** (2026), 28, doi:10.1007/s00332-026-10242-2, arXiv:2503.04701.

**[BL83]** H. Berestycki and P.-L. Lions, *Nonlinear scalar field equations, I existence of a ground state*, Arch. Ration. Mech. Anal. **82** (1983), 313-345, doi:10.1007/BF00250555.

**[CDSS16]** M. Creek, R. Donninger, W. Schlag and S. Snelson, *Linear stability of the Skyrmion*, Int. Math. Res. Not. IMRN **2017**, no. 8, 2497-2537, doi:10.1093/imrn/rnw114, arXiv:1603.03662.

**[CKS23]** R. Carles, C. Klein and C. Sparber, *On ground state (in-)stability in multi-dimensional cubic-quintic Schrödinger equations*, ESAIM Math. Model. Numer. Anal. **57** (2023), 423-443, doi:10.1051/m2an/2022085, arXiv:2012.11637.

**[CLS24]** A. Cohen, Z. Li and W. Schlag, *Uniqueness of excited states to $-\Delta u+u-u^3=0$ in three dimensions*, Anal. PDE **17** (2024), 1887-1906, doi:10.2140/apde.2024.17.1887, arXiv:2101.08356.

**[Cof72]** C. V. Coffman, *Uniqueness of the ground state solution for $\Delta u-u+u^3=0$ and a variational characterization of other solutions*, Arch. Ration. Mech. Anal. **46** (1972), 81-95, doi:10.1007/BF00250684.

**[Col85]** S. Coleman, *Q-balls*, Nucl. Phys. B **262** (1985), 263-283, doi:10.1016/0550-3213(85)90286-x.

**[FLS76]** R. Friedberg, T. D. Lee and A. Sirlin, *Class of scalar-field soliton solutions in three space dimensions*, Phys. Rev. D **13** (1976), 2739-2761, doi:10.1103/PhysRevD.13.2739.

**[Gri90]** M. G. Grillakis, *Regularity and asymptotic behavior of the wave equation with a critical nonlinearity*, Ann. of Math. **132** (1990), 485-509, doi:10.2307/1971427.

**[GSS87]** M. Grillakis, J. Shatah and W. Strauss, *Stability theory of solitary waves in the presence of symmetry, I*, J. Funct. Anal. **74** (1987), 160-197, doi:10.1016/0022-1236(87)90044-9.

**[Haj26]** H. Hajaiej, *Around the conjecture of Lewin and Rota-Nodari*, preprint (2026), arXiv:2612.31848v1.

**[HRRV21]** J. Heeck, A. Rajaraman, R. Riley and C. B. Verhaaren, *Understanding Q-balls beyond the thin-wall limit*, Phys. Rev. D **103** (2021), 045008, doi:10.1103/PhysRevD.103.045008.

**[KOPV17]** R. Killip, T. Oh, O. Pocovnicu and M. Vişan, *Solitons and scattering for the cubic-quintic nonlinear Schrödinger equation on $\mathbb R^3$*, Arch. Ration. Mech. Anal. **225** (2017), 469-548, doi:10.1007/s00205-017-1109-0, arXiv:1409.6734.

**[LP92]** T. D. Lee and Y. Pang, *Nontopological solitons*, Phys. Rep. **221** (1992), 251-350, doi:10.1016/0370-1573(92)90064-7.

**[LRN20]** M. Lewin and S. Rota Nodari, *The double-power nonlinear Schrödinger equation and its generalizations: uniqueness, non-degeneracy and applications*, Calc. Var. Partial Differential Equations **59** (2020), 197, doi:10.1007/s00526-020-01863-w.

**[Luo26]** H. Luo, *Uniqueness of positive normalized solutions for the double-power nonlinear Schrödinger equation in $\mathbb R^3$*, preprint (2026), arXiv:2611.38524v2.

**[MS12]** M. Mai and P. Schweitzer, *Energy momentum tensor, stability, and the D-term of Q-balls*, Phys. Rev. D **86** (2012), 076001, doi:10.1103/PhysRevD.86.076001, arXiv:1206.2632.

**[NS20]** E. Nugaev and A. Shkerin, *Review of nontopological solitons in theories with U(1)-symmetry*, J. Exp. Theor. Phys. **130** (2020), 301-320, doi:10.1134/S1063776120020077, arXiv:1905.05146.

**[PS17]** A. G. Panin and M. N. Smolyakov, *Problem with classical stability of U(1) gauged Q-balls*, Phys. Rev. D **95** (2017), 065006, doi:10.1103/PhysRevD.95.065006, arXiv:1612.00737.

**[Ros68]** G. Rosen, *Particlelike solutions to nonlinear complex scalar field theories with positive-definite energy densities*, J. Math. Phys. **9** (1968), 996-998, doi:10.1063/1.1664693.

**[Sha83]** J. Shatah, *Stable standing waves of nonlinear Klein-Gordon equations*, Commun. Math. Phys. **91** (1983), 313-327, doi:10.1007/BF01208779.

**[SS85]** J. Shatah and W. Strauss, *Instability of nonlinear bound states*, Commun. Math. Phys. **100** (1985), 173-190, doi:10.1007/BF01212446.

**[SS98]** J. Shatah and M. Struwe, *Geometric Wave Equations*, Courant Lecture Notes in Mathematics 2, American Mathematical Society (1998), doi:10.1090/cln/002.

**[ST00]** J. Serrin and M. Tang, *Uniqueness of ground states for quasilinear elliptic equations*, Indiana Univ. Math. J. **49** (2000), 897-923, doi:10.1512/iumj.2000.49.1893.

**[TCS08]** M. I. Tsumagari, E. J. Copeland and P. M. Saffin, *Some stationary properties of a Q-ball in arbitrary space dimensions*, Phys. Rev. D **78** (2008), 065021, doi:10.1103/PhysRevD.78.065021.

**[VK73]** N. G. Vakhitov and A. A. Kolokolov, *Stationary solutions of the wave equation in a medium with nonlinearity saturation*, Radiophys. Quantum Electron. **16** (1973), 783-789, doi:10.1007/BF01031343.

**[Wei85]** M. I. Weinstein, *Modulational stability of ground states of nonlinear Schrödinger equations*, SIAM J. Math. Anal. **16** (1985), 472-491, doi:10.1137/0516034.

**[ZWZ25]** J. Zhang, C. Wang and S. Zhu, *Monotonicity conjectures and sharp stability for solitons of the cubic-quintic NLS on $\mathbb R^3$*, preprint (2025), arXiv:2511.00471v1.

**[ZZ23]** J. Zhang and S. Zhu, *The monotonicity conjecture and stability of solitons for the cubic-quintic NLS on $\mathbb R^3$*, preprint (2023), arXiv:2306.13950v2.
