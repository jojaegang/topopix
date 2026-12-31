# Appendix: Simulation details and 6T1C circuits

This file gives the simulation conditions and layout rules behind Figs. 3 to 5 of the paper, the 6T1C circuits with two-phase switching (Section S5), the numbers of circuits under relaxed conditions (Section S6), and the search for published circuits (Section S7). Section, figure, table, and equation numbers without S refer to the paper. References marked with S are listed at the end. The scripts and result files for each part are listed in the [README](../README.md).

## S1. Simulation Conditions

The six circuits in Fig. 2 were simulated with ngspice [S1]. The supply voltages, transistor sizes, and storage capacitance were taken from a published 7T1C circuit [S2]. $V_{DD}$ was 4.6 V, $V_{SS}$ and $V_{init}$ were −3 V, and the control signals switched between 8 and −7 V. The channel dimensions (width × length) were 3 µm × 16 µm for the driving TFT and 3 µm × 3 µm for the switches. $C_{st}$ was 50 fF. The off-state leakage model was fitted to the leakage measured as a function of the source–drain voltage in the same paper. The data cover bias-aged transistors at 60 °C and room temperature and fresh transistors at room temperature. For the bias-aged transistors at a source–gate voltage of −5 V and source–drain voltages of 0.2–4.8 V, the maximum difference between the fit and the data extracted from the published plot was 5.2% at 60 °C and 12.1% at room temperature. The paper gives a source–gate voltage of +5 V for this measurement and −5 V for a similar measurement at several temperatures. I used −5 V because the leakage is an off-state current. At a source–drain voltage of 0.1 V, the fit at 60 °C was 32%–40% below the data measured at different gate voltages. For the fresh transistors, data were available at only three source–drain voltages (0.1, 0.5, and 5 V), and the fit differed from them by −52% to +26%. The leakage was assumed to increase exponentially with the gate voltage, and the coefficient for the bias-aged transistors at room temperature was assumed. The simulations at the two temperatures differed only in the leakage model. I assumed the on-state characteristics (with a threshold voltage of −2 V and a subthreshold swing of 0.25 V/decade), the OLED characteristics, and a duration of 5 µs for each of the initialization and programming phases. The transistor current followed a square law above threshold and decreased exponentially below it. Both regions were described by (S1) and (S2) below, in which the effective gate voltage $q$ has the form of the interpolation in the EKV model [S3]. The assumed transconductance parameter (mobility times gate capacitance per area) was 2.3 µA/V², the channel-length modulation parameter was 0.01 V⁻¹, the overlap capacitance was 1.2 fF on each side of a transistor, and the channel capacitance of the driving TFT was a constant 15 fF between its gate and source. The channel charge of the switches was neglected except in the tests of Sections S2 and S4. The OLED had a capacitance of 200 fF, a voltage of 3 V at 100 nA, and an ideality factor of 5.04. The transition time of the control signals was 0.2 µs. Each phase began 1 µs after the start of the transition that ended the previous phase, and the phase durations were also measured between the starts of the transitions. The emission phase lasted 1/60 or 1/20 s, and the initialization and programming phases preceded this interval. The data voltage of each circuit was adjusted between 0.1 and 5.6 V to give the same average current within 1%. For the results in the figures, the highest values were needed at 1 nA and reached 4.70 V, which is above $V_{DD}$. The differences among the circuits are therefore more meaningful than the absolute values. As in Fig. 2, the anode was reset during programming in the circuits with separate-switch initialization and during initialization in the other circuits. The current drift during a frame was defined as the relative change between two 0.5-ms averages, one starting 2 ms after the beginning of emission and the other covering the final 0.5 ms of the frame. A positive value means that the current increased.

All transistors were p-type. The on-state current from source to drain was

$$I_{on}=\frac{k_p W}{2L}\left[q(V_{SG}-|V_{th}|)^2-q(V_{DG}-|V_{th}|)^2\right]\left(1+\lambda |V_{SD}|\right), \quad (S1)$$

$$q(v)=a\ln\left(1+e^{v/a}\right), \quad a=\frac{2\,SS}{\ln 10}, \quad (S2)$$

where $k_p$ = 2.3 µA/V², $\lambda$ = 0.01 V⁻¹, and $SS$ = 0.25 V/decade. The off-state leakage of a switch was added to this current as

$$I_{off}=\left[I_c\tanh\frac{V_{SD}}{0.1\,\mathrm{V}}+I_l\sinh\frac{V_{SD}}{V_l}\right]\exp\left[k_g\left(V_{off}-5\,\mathrm{V}\right)\right], \quad (S3)$$

where $V_{off}$ is the gate voltage above the higher of the source and drain voltages and is zero when this difference is negative. For numerical stability, the argument of the hyperbolic sine was limited to ±14, and a resistance of 10¹⁸ Ω was connected in parallel with each switch. The leakage of the driving TFT was neglected except for a resistance of approximately 5 × 10¹⁸ Ω. Table S1 gives the parameters for a switch of 3 µm × 3 µm.

**Table S1.** Parameters of the off-state leakage in (S3)

| Transistors | $I_c$ (fA) | $I_l$ (fA) | $V_l$ (V) | $k_g$ (V⁻¹) |
| --- | --- | --- | --- | --- |
| Bias-aged, 60 °C | 1.485 | 29.56 | 2.32 | 0.09 |
| Bias-aged, room temperature | 1.070 | 1.852 | 1.86 | 0.066 |
| Fresh, room temperature | 0 | 3.96 | 0.75 | 0.58 |

The OLED was a diode with a saturation current of 10⁻¹⁷ A at the default temperature of ngspice (27 °C). Each simulation contained a shortened frame of 1 ms with the data voltage for 100 nA, followed by the frame that was evaluated. In the tests with other device parameters, other values of $V_{init}$, or channel charge, both frames had the same data voltage. The maximum time step was 100 µs, and the ngspice tolerances were reltol = 10⁻⁵, abstol = 10⁻¹⁶ A, vntol = 10⁻⁸ V, chgtol = 10⁻¹⁹ C, and gmin = 10⁻¹⁶ S. The average current was taken over the entire emission phase. ngspice calculated the averages from the time points within each interval. With a maximum time step of 2 µs, the current drift of the six circuits at 60 °C, 60 Hz, and 100 nA changed by at most 0.05 percentage points. For the response to a supply-voltage change, $V_{DD}$ was lowered by 0.1 V within 0.2 µs, starting 0.5 µs after the start of the transition that ended programming, and remained at this value until the end of the frame.

## S2. Tests of the Results Without Wiring Capacitance

At 60 °C, 60 Hz, and 100 nA, all six circuits compensated for a ±0.3-V shift in the threshold voltage of the driving TFT with a current error within about ±1.1%. With bias-aged transistors, the error increased at lower currents and refresh rates and reached 13% at 1 nA and 20 Hz. With the leakage of fresh transistors, it reached 25% at 100 nA in the circuits with a switch between N and $V_{init}$. These errors do not include the channel charge that the N–X switch releases when it turns off. A channel charge corresponding to 2.6 fF in every switch was then added. It was proportional to $q(V_{SG}-|V_{th}|)$ and $q(V_{DG}-|V_{th}|)$, with half of the capacitance assigned to each side of the switch. With this charge, the error at 100 nA had the opposite sign and a magnitude of 1.9%–2.5%, whereas the current drift changed by less than 0.1 percentage points.

The advantage of the anode-tied circuit originates from the voltage across the switch and therefore depends on the bias level and leakage characteristics. When $V_{init}$ was raised from −3 to −1 V, the current drift with separate-switch initialization decreased from 10.1% to 5.1%, whereas that of the anode-tied circuit remained at 3.7%. With a 50-fA leakage current that is nearly independent of the source–drain voltage, both values were approximately 5.9%. At 1 nA, the voltage between N and $V_{init}$ is approximately 5.8 V, and the leakage is extrapolated beyond the measured range. With the leakage of fresh transistors, the circuits with a switch between N and $V_{init}$ could not reach 1 nA, and Fig. 3(c) therefore compares low currents only for the bias-aged transistors.

The simulations were repeated in 58 cases with other values of the assumed parameters. In 18 cases, one parameter was set to one end of its range. In the other 40 cases, all parameters were drawn together by Latin hypercube sampling, with target currents of 10–100 nA and the leakage of bias-aged transistors at 60 °C or room temperature. The ranges were 1.0–3.0 V for $|V_{th}|$, 1.15–4.6 µA/V² for $k_p$, 0.15–0.40 V/decade for $SS$, 0–0.05 V⁻¹ for $\lambda$, 0.4–2.4 fF for the overlap capacitance, 5–30 fF for the channel capacitance of the driving TFT, and 50–400 fF, 2.3–3.7 V, and 3–8 for the capacitance, voltage at 100 nA, and ideality factor of the OLED. The ranking of the three initialization types was the same in all cases, and the current drift was smaller by a factor of 1.8–4.1 with anode-tied than with separate-switch initialization. The error for a threshold-voltage shift of ±0.3 V depended more strongly on the assumed values and reached 5.1% in the worst case without channel charge.

## S3. Layout and Wiring Capacitance

The layouts were generated in a cell of 27.5 µm × 55 µm, which contains a grid of 5 × 11 squares with a side length of 5 µm and an empty strip of 2.5 µm. The minimum width and spacing were 2 µm. The control lines and all shapes in the active layer were 3 µm wide, the other wires were 2 µm wide, and the contacts were squares of 2 µm in pads of 3 µm. Each control line is a straight horizontal line in its own grid row, and the driving TFT and $C_{st}$ occupy a block of three by three grid squares that no control line crosses.

The generator is described in Section VI-B of the paper. It combines simulated annealing [S4], shortest-path routing [S5], and negotiated congestion [S6]. Each search had 6000 steps, and each step applied one to three random changes. A placement with overlapping shapes was not routed and received a cost of 1000 plus 100 for each overlap. The temperature of the simulated annealing decreased geometrically from 60 to 0.6 in units of the cost function. The nets were routed in up to 14 iterations. The factor for present congestion started at 0.7 and increased by a factor of 1.6 in each iteration, and the history cost of a shared position increased by 0.6. Each remaining conflict added 25 to the cost. The search was run 120 times for each circuit with single-gate switches, 300 times for each anode-tied circuit with dual-gate switches, and 900 times for the circuit with separate-switch initialization and dual-gate switches, for which layouts without conflicts were found less often. The runs were divided equally among three weights (0.5, 2, and 5) for the additional routing cost of N near the control and data lines. The layouts found with each weight were ranked by cost, and 12 layouts with different extracted capacitances were taken in turn from the top of the three lists for each circuit. The first 6 of them were used for the results with 6 layouts in Fig. 5. For the drawings in Fig. 4, the layout with the smallest sum of the current changes caused by a threshold-voltage shift, a data-line step, and a $V_{DD}$ step was chosen among the layouts with similar positions of the control lines.

The capacitances between the conductors were obtained by solving the Laplace equation in three dimensions, as in earlier work on wiring capacitance [S7]. The equation was discretized with finite volumes on a lateral grid of 0.5 µm and solved with the preconditioned conjugate gradient method [S8]. The boundaries were periodic, and the conductors in neighboring cells had the same voltages as those in the simulated cell. The assumed thicknesses were 0.12 µm for the gate insulator, as in a simulated low-temperature polycrystalline silicon (LTPS) TFT [S9], 0.15 µm for the capacitor dielectric, 0.5 µm for the interlayer dielectric, and 2 µm for the planarization layer. The relative permittivities of these layers were 3.9, 7.0, 5.0, and 3.5, respectively, and that of the 3-µm layer below the transistors was 4.0. The source/drain metal was 0.6 µm thick, and the active and gate layers were 0.05 µm thick in the model. A conducting plane on top of the planarization layer represented the OLED anode and was connected to A, and its capacitances to all other conductors were included. No field lines crossed the lower surface of the model. The transistor channels were excluded from the extraction because their capacitance belongs to the transistor model. The iteration ended when the preconditioned residual norm had decreased by a factor of 10⁷.

The simulated $C_{st}$ was kept at 50 fF in every layout to compare the circuits at the same storage capacitance. The drawn plate areas were 120, 134, or 144 µm², which would give 50–60 fF with the assumed dielectric. This parallel-plate capacitance was replaced by 50 fF, and the fringing capacitance at the edges of the plates was counted as wiring capacitance. The driving TFT was also simulated with its nominal dimensions. Its bent channel had a drawn area of 54 µm² instead of 48 µm². The overlap capacitance was 0.8 fF on each side of a transistor, which is the value reported for a switch in [S2], instead of the 1.2 fF used without wiring. This difference has little effect on the comparison because the current drift without wiring differed by at most approximately 1 percentage point from the value at 1.2 fF when the overlap capacitance was varied from 0.4 to 2.4 fF, and the ranking remained the same. The extraction of a single switch gave 0.44 fF per gate edge on the grid of 0.5 µm and 0.51 fF on a grid of 0.25 µm. In the simulations with the 0.5-µm grid, 0.43 fF was taken as included in the extracted capacitances, and only the remaining 0.37 fF was added to the transistor model. The difference of 0.01 fF from the extracted value has a negligible effect. When the extraction was repeated on a grid of 0.25 µm for two layouts per circuit and 0.29 fF was added instead, the current drift with single-gate switches changed by less than 0.1 percentage points, and the current spread with dual-gate switches increased by up to 0.2 percentage points. The wiring added 7–16 fF to N. At 60 °C, 60 Hz, and 100 nA, the largest current error for a 0.3-V decrease in the magnitude of the threshold voltage was 3.9% among all layouts with single-gate switches when the channel charge was neglected. At 1 nA, it was 10.3%.

## S4. Dual-Gate Switches

Each dual-gate switch consisted of two series transistors of 3 µm × 3 µm with a common control line. In the anode-tied circuit with one dual-gate switch, only the N–X switch has a dual gate, which is the same configuration as in [S10]. The intermediate node was shielded by an area of Gate 2 connected to $V_{DD}$ [S11]. The extracted shield capacitance was approximately 5.7 fF, and it was varied in Fig. 5(b) by changing the thickness of the dielectric between the two gate layers. The spread of the circuit with separate-switch initialization decreases with decreasing shield capacitance because the voltage of N lies between the voltages of the two intermediate nodes and the leakage currents partly cancel [S12].

The ranking of the three configurations also depends on the capacitance between the intermediate node and the control line and on the channel charge, which increase the voltage step of the intermediate node when the switch turns off. The shield screens part of the field at the gate edges, and the overlap capacitance at these edges was approximately 0.6 fF instead of 0.8 fF in the simulations of Fig. 5. When it was increased to 0.8 fF, the median spreads at 5.7 fF decreased to 1.0% for separate-switch initialization and to 0.5% and 0.6% for the anode-tied circuit with one and two dual-gate switches. The anode-tied circuit with one dual-gate switch then had the smallest median spread at 5.7, 3.4, and 2.8 fF but not at 5.1 and 4.2 fF. When a channel charge corresponding to 2.6 fF per transistor was added as well in three layouts per circuit, the anode-tied circuit with two dual-gate switches had the smallest median at 5.7 and 5.1 fF, and that with one dual-gate switch had the smallest median at 3.4 and 2.8 fF. At 4.2 fF, the medians of the circuit with separate-switch initialization and the anode-tied circuit with one dual-gate switch were nearly equal (0.14% and 0.16%). The spread of the anode-tied circuit with one dual-gate switch remained below 0.9% in all of these cases.

## S5. 6T1C Circuits With Two-Phase Switching

In these circuits, one initialization transistor connected to A, N, or X initializes both N and A because the N–X and X–A switches are also turned on during initialization. This method is called shared-switch initialization. One of the circuits has the same connections as the early 6T1C circuit without anode reset [S13], and only the timing of its switches differs. One transistor is saved compared with single-phase switching, but four or five control signals are needed instead of three. The argument in Section IV-A of the paper does not apply to this drive method because one switch can serve two phases, and the number of circuits therefore relies on the phase-by-phase filtering and the branching search. The survey found no published example of the circuits with the initialization transistor at N or X and $C_{st}$ connected to $V_{init}$. The circuit with the initialization transistor at A and $C_{st}$ connected to $V_{init}$ appears in two patents, the earlier of which has a priority date in 2020 [S14].

The six 6T1C circuits in Fig. S1 were simulated under the conditions of Section S1, with single-gate switches and without wiring capacitance. The N–X switch was on during initialization and programming, the X–A switch was on during initialization and emission, and both were off in the 1-µs intervals between the phases. Keeping the N–X switch on between initialization and programming changed the current drift by less than 0.1 percentage points at 100 nA. Table S2 shows the results with both switches off between the phases and with the five control signals in Fig. S1.

![The six 6T1C circuits](figs1_six_6t1c.svg)

**Fig. S1.** All 6T1C topologies with anode reset when a switch may be on in two phases. One initialization transistor (blue) serves both the gate N and the anode A. The numbers at the gates give the phases in which each switch is on (1, initialization; 2, programming; 3, emission). Current from $V_{DD}$ to $V_{init}$ during initialization is not allowed. The text below each circuit gives the result of the literature survey.

**Table S2.** Simulated characteristics of the 6T1C circuits at 60 °C, 60 Hz, and 100 nA

| Circuit | Initialization transistor connected to, $C_{st}$ connected to | Current drift (%) | $V_{DD}$ −0.1 V (%) |
| --- | --- | --- | --- |
| Fig. S1(a) | A, $V_{DD}$ | 1.9 | −1.1 |
| Fig. S1(b) | N, $V_{DD}$ | 10.0 | −1.7 |
| Fig. S1(c) | X, $V_{DD}$ | 1.9 | −1.1 |
| Fig. S1(d) | A, $V_{init}$ | 1.9 | −20.2 |
| Fig. S1(e) | N, $V_{init}$ | 10.1 | −20.4 |
| Fig. S1(f) | X, $V_{init}$ | 1.9 | −20.2 |

*The last column shows the change in average current for a 0.1-V decrease in $V_{DD}$ after programming.*

When the initialization transistor was connected to A or X, the current drift was 1.9%, which is approximately half the 3.7% drift of the anode-tied 7T1C circuits. In these four circuits, the N–X switch is the only off-state switch connected to N, whereas the anode-tied 7T1C circuits have two such switches. When the initialization transistor was connected to N, the drift was nearly the same as with separate-switch initialization because approximately 5 V is again applied between N and $V_{init}$. The response to a $V_{DD}$ change again depended on the connection of $C_{st}$. The smaller drift is obtained with one fewer transistor but requires additional control lines. These lines occupy area in the pixel and add coupling capacitance, which can increase the error of the threshold-voltage compensation. The values in Table S2 do not include this effect.

## S6. Number of Circuits Under Relaxed Conditions

Table III of the paper lists the circuits with the fewest transistors. Table S3 gives the numbers of all circuits with anode reset, including those with more transistors.

**Table S3.** Number of voltage-programmed circuits with anode reset

| Assumption | Single-phase, 5T1C | Single-phase, 7T1C | Two-phase, 4T1C | Two-phase, 5T1C | Two-phase, 6T1C | Two-phase, 7T1C |
| --- | --- | --- | --- | --- | --- | --- |
| Basic assumptions (Table I) | 0 | 6 + 0 | 0 | 0 | 6 + 0 | 6 + 14 |
| Different initialization voltages for N and A | 0 | 3 + 0 | 0 | 0 | 0 | 12 + 4 |
| Current from $V_{DD}$ to $V_{init}$ allowed | 0 | 6 + 0 | 0 | 0 | 6 + 6 | 6 + 0 |
| Simultaneous emission | 0 + 3 | 6 + 0 | 0 | 0 + 6 | 6 + 3 | 6 + 10 |
| Simultaneous emission and $V_{DD}$-to-$V_{init}$ current allowed | 0 + 3 | 6 + 0 | 0 + 3 | 0 | 6 + 6 | 6 + 0 |
| One additional unnamed node | 0 | 6 + 0 | 0 | 0 | 6 + 0 | 6 + 20 |

*Each nonzero entry is shown as the number of circuits with data applied to S plus the number with data applied to the capacitor. Single-phase switching has no 4T1C or 6T1C circuits.*

The conditions in Section II-B of the paper were changed as follows. With two initialization voltages, N must be connected to its initialization line during initialization, the last reset of A must be to the other line, and P may be connected to either line. When current from $V_{DD}$ to $V_{init}$ is allowed, S and X are no longer treated as connected during initialization, and only connections made by the switches themselves count as shorts. With simultaneous emission, P may also be connected to the data line during emission, which then has a constant voltage.

In Fig. 1 of the paper, a rejected case is counted at the first violated rule. The order is a short between voltage lines, a connection that may turn on the OLED, gate not initialized, and floating P for initialization. For programming, it is a short between voltage lines, threshold voltage not sensed, shorted TD or $C_{st}$, a connection that may turn on the OLED, and data not stored. For emission, it is a short between voltage lines, no current path, X connected to a voltage line, gate not isolated, data line connected, and P not held.

An additional unnamed node allows connections to the intermediate node between two series transistors. This node adds no circuits with data applied to S for either drive method. For single-phase switching, the reason follows from Section IV-A of the paper. Including the additional node in a group requires one more switch, bringing the circuit total above the limit of six. New circuits appear only among the 7T1C circuits with two-phase switching and data input through the capacitor.

The threshold voltage is also canceled when the data voltage is applied to P and P is connected to $V_{DD}$ instead of $V_{init}$ during emission. The overdrive voltage is then $V_{data}-V_{DD}$, and the data voltage must be higher than $V_{DD}$. This case is not included in Table I of the paper. When it is added to the basic assumptions, the circuits with single-phase switching do not change, and the number of 7T1C circuits with two-phase switching and data input through the capacitor increases from 14 to 23. Of these 23 circuits, 20 remain when P is not allowed to be connected to the data line during initialization.

## S7. Search for Published Circuits

The published circuits in Table IV of the paper were collected from December 29 to 31, 2026. The first search was not exhaustive. It combined web queries, title searches in Crossref, and searches of class G09G 3/3233 of the International Patent Classification, which covers pixel circuits that control the current of the light-emitting element, with phrases describing the connections. The second search targeted the 7T1C and 6T1C topologies with anode reset for which the first search had found no example. It comprised 123 patent queries, mainly in USPTO Patent Public Search and Google Patents, and 82 literature queries, mainly in OpenAlex and by web search, in English, Chinese, Korean, and Japanese. Of the 280 patent documents and 51 papers screened in the second search, 12 papers could not be read in full. A circuit was included only when its connections could be confirmed in the original document.

## References

[S1] H. Vogt, G. Atkinson, D. Warning, and P. Nenzi, *Ngspice User's Manual*, version 47, 2026. [Online]. Available: https://ngspice.sourceforge.io/docs.html

[S2] K. C. Moon and J.-H. Jeon, "A 20 Hz LTPS TFT-only 8T1C AMOLED pixel circuit with over tenfold leakage current reduction by source–drain voltage control," *Electronics*, vol. 15, no. 10, Art. no. 2226, May 2026, doi: 10.3390/electronics15102226.

[S3] C. C. Enz, F. Krummenacher, and E. A. Vittoz, "An analytical MOS transistor model valid in all regions of operation and dedicated to low-voltage and low-current applications," *Analog Integr. Circuits Signal Process.*, vol. 8, no. 1, pp. 83–114, Jul. 1995, doi: 10.1007/BF01239381.

[S4] S. Kirkpatrick, C. D. Gelatt, and M. P. Vecchi, "Optimization by simulated annealing," *Science*, vol. 220, no. 4598, pp. 671–680, May 1983, doi: 10.1126/science.220.4598.671.

[S5] E. W. Dijkstra, "A note on two problems in connexion with graphs," *Numer. Math.*, vol. 1, no. 1, pp. 269–271, Dec. 1959, doi: 10.1007/BF01386390.

[S6] L. McMurchie and C. Ebeling, "PathFinder: A negotiation-based performance-driven router for FPGAs," in *Proc. 3rd Int. ACM Symp. Field-Programmable Gate Arrays*, Feb. 1995, pp. 111–117, doi: 10.1145/201310.201328.

[S7] A. Seidl, H. Klose, M. Svoboda, J. Oberndorfer, and W. Rosner, "CAPCAL—A 3-D capacitance solver for support of CAD systems," *IEEE Trans. Comput.-Aided Design Integr. Circuits Syst.*, vol. 7, no. 5, pp. 549–556, May 1988, doi: 10.1109/43.3192.

[S8] M. R. Hestenes and E. Stiefel, "Methods of conjugate gradients for solving linear systems," *J. Res. Nat. Bur. Standards*, vol. 49, no. 6, pp. 409–436, Dec. 1952, doi: 10.6028/jres.049.044.

[S9] H. I. Kim, J. M. Sung, H. U. Cho, Y. J. Kim, Y. G. Park, and W. Y. Choi, "LTPS TFTs with an amorphous silicon buffer layer and source/drain extension," *Electronics*, vol. 10, no. 1, Art. no. 29, Jan. 2021, doi: 10.3390/electronics10010029.

[S10] K. Kim, "Pixel and display device including pixel," Korean Patent Appl. 10-2023-0057510 A, May 2, 2023.

[S11] Y. Cho, H. Kim, J.-S. Moon, S.-K. Lee, and Y. Kim, "Pixel and organic light emitting display device including the same," U.S. Patent 10 943 965 B2, Mar. 9, 2021.

[S12] Q. Lai, Y. Zhu, J. Yang, and P. An, "Display panel and display device," U.S. Patent 11 626 069 B2, Apr. 11, 2023.

[S13] H.-K. Chung, Y.-W. Kim, C.-Y. Oh, O.-K. Kwon, and S.-M. Choi, "Organic light emitting device pixel circuit and driving method therefor," U.S. Patent 7 414 599 B2, Aug. 19, 2008.

[S14] Y. Huang, Y. Long, W. Huang, and B. Wang, "Pixel driving circuit, driving method thereof and display panel," U.S. Patent 11 688 345 B2, Jun. 27, 2023.
