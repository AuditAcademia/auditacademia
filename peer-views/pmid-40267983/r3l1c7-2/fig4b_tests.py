import numpy as np
from scipy.stats import fisher_exact, chi2_contingency
import statsmodels.api as sm
t=np.array([[21,148],[82,549]])
print("chi2 no correction P %.4f ; Yates P %.4f ; Fisher %.4f"%(chi2_contingency(t,correction=False)[1],chi2_contingency(t)[1],fisher_exact(t)[1]))
# sig+ pks+ by age: <50 vs 50+
print("sig+ pks+: <50 2/43 vs 50+ 19/126 Fisher P %.4f"%fisher_exact([[2,41],[19,107]])[1])
# unadjusted logistic Wald P (what an adjusted logistic would approximate)
y=np.r_[np.ones(21),np.zeros(148),np.ones(82),np.zeros(549)]; x=np.r_[np.ones(169),np.zeros(631)]
m=sm.Logit(y,sm.add_constant(x)).fit(disp=0); print("unadjusted logistic Wald P %.4f, OR %.4f"%(m.pvalues[1],np.exp(m.params[1])))
