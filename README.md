# robust_CQSE
Collective estimation method for the quantile spectrum with applications in Huangshan tourists and epilepsy EEG data analysis


In this paper, we propose a nonparametric collective quantile spectrum estimation (CQSE) method that uses a shared set of adaptive basis functions to capture similarities among quantile spectra over a range of quantile levels in a low-dimensional space. The basis coefficients are then estimated by minimizing a penalized quantile Whittle likelihood approximation, in which quantile periodograms replace ordinary periodograms. To ensure smoothness across both frequency and quantile levels, we incorporate two penalty terms into the Whittle likelihood approximation. We establish theoretical properties of the proposed estimator through asymptotic analysis. Simulation studies demonstrate that the proposed method achieves higher estimation accuracy than several competing methods. Finally, we show that the proposed estimator can detect hidden periodicities in tourist arrival data from Mount Huangshan and in EEG data from epilepsy patients.

'fn.R': functions;
'APP2.R': code for the two examples;

To obtain the Yellow Mountain data and the EEG data, please contact 22145@ahu.edu.cn.
