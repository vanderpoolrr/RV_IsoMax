## Data Import and Beat Selection
- Upload the RV pressure-time data and the program should automatically detect Xper 2018, Xper-AZ, and digitized spreadsheet data formats. For digitized spreadsheet data, confirm that time and pressure are correctly interpreted and that the waveform is in the expected units (typically seconds or milliseconds for time and mmHg for pressure, as applicable to the input workflow).
- Inspect the pressure trace and the automatically detected beat boundaries.
- Review the identified-beats and select representative beats and exclude beats with artifacts or atypical morphology when appropriate.
- Inspect the overlaid beats and the averaged waveform before estimating Pmax.

> ** Important:** Information on how to convert the binary PWS/PW6 XPER files is available in the (Source_code folder)[Source_code/read_Xper_pw6_20261116.m]

**Why this matters:** Beat selection can affect the morphology of the averaged pressure trace and therefore the fitted isovolumetric regions. 
<p align="center">
  <img src = "RV-IsoMax-Figures/2-Single-beat-Selection.png" width = "40%" alt="RV IsoMax beat selection">
  <br>
  <em> Figure 2. Data Import and Beat Selection.</em>
</p>  

## Pmax Estimation and fitting-region review
The user then has the ability to adjust the contraction and relaxation fit regions in cases of sub-optimal fits. The corresponding pressure derivative plots (dp/dt, d2p/dt2 and d3p/dt3) are displayed as a reference. Best practice is to make only small adjustments to the relaxation region. 

- The application automatically identifies candidate isovolumetric contraction and relaxation regions and performs an initial sinusoidal fit to estimate **Pmax**.
- Inspect whether the selected regions correspond to physiologically plausible portions of early contraction and late relaxation, rather than relying solely on the displayed Pmax value.
- The interface displays derivative-based landmarks and the first, second, and third pressure derivatives to support review.
- When needed, adjust the contraction or relaxation boundaries with the interface controls and reassess the fitted curve.

**Displayed terms**

| Term | Meaning |
|---|---|
| Pmax | Estimated maximum isovolumetric RV pressure |
| Max RVP | Maximum observed RV pressure in the analyzed waveform |
| RV EDP | RV end-diastolic pressure landmark |
| RV ESP | RV end-systolic pressure landmark |
| Pinf | Inflection pressure landmark |
| dP/dt | First derivative: rate of RV pressure change |
| d²P/dt², d³P/dt³ | Higher pressure derivatives used to aid landmark identification |

**Review checkpoint:** Ensure that the fitted sinusoid is compatible with the selected pressure regions and that Pmax is physiologically plausible. 

<p align="center">
  <img src = "RV-IsoMax-Figures/3-RV-IsoMax-method.png" width = "40%" alt="RV IsoMax Pmax estimation">
  <br>
  <em> Figure 3. RV IsoMax: Pmax estimation and refinement.</em>
</p> 

## Quality checks
Two important conditions are identified in the workflow. These alerts are quality-control prompts
### A. Sinusoidal fit does not converge
The fitting algorithm has not produced a converged estimate with the current regions. Reinspect the waveform, particularly the late relaxation and early contraction boundaries, and refine them as appropriate. 

### B. Estimated Pmax is below measured peak RV pressure
An estimated Pmax pressure below the observed peak RV pressure is flagged for review. Inspect the selected landmarks, waveform quality, and fitting regions before accepting or repeating the analysis.

<p align="center">
  <img src = "RV-IsoMax-Figures/4-RV-IsoMax-Error-Checking.png" width = "40%" alt="RV IsoMax: Error Checking">
  <br>
  <em> Figure 4. RV IsoMax Error checking.</em>
</p> 

## Comparison of single-beat Methods
- Compare the fitted curves and Pmax estimates on the same waveform.
- Differences may arise from the definition of the fitting regions and the underlying estimation approach.
- Review whether any method's estimate is sensitive to landmark selection or pressure-signal processing.

<p align="center">
  <img src = "RV-IsoMax-Figures/5-RV-IsoMax-comparison.png" width = "40%" alt="RV IsoMax: Method Comparison">
  <br>
  <em> Figure 5. Comparison of single-beat methods for estimating Pmax.</em>
</p> 

## RV function and estimated pressure-volume loops
Estimated RV pressure-volume relationships and a results display comparing RV IsoMax, second-derivative, and Piecewise outputs
- Select the Pmax estimation method to use for the displayed RV functional assessment.
- The interface illustrates pressure-based estimates and options to incorporate measured **stroke volume (SV)** and **end-diastolic volume (EDV)** when available.
- Review the resulting estimated pressure-volume relationships and calculated measures such as **Ees**, **Ees/Ea**, and estimated **RVEF**, as supported by the selected inputs.

**Caution:** These are reconstructed or estimated pressure-volume relationships, not directly acquired multi-beat pressure-volume loops. Measures involving volume depend on the volume inputs and assumptions used.
<p align="center">
  <img src = "RV-IsoMax-Figures/6-PVloop-and-function.png" width = "40%" alt="RV IsoMax: PV loops and RV function">
  <br>
  <em> Figure 6. RV function and derived pressure-volume loops. .</em>
</p> 
