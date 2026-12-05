base_par = list(a0 = log(1.4e-3), aL = -0.4, aA = -0.2, aU = 0,      # treatment initiation rate
                d0 = log(1.7e-4), dL =  0.5, dA =  0.6, dU = 0,      # outcome hazard
                m0 = log(5.5e-4), mL =  0.6, mA =  0.5, mU = 0,      # death hazard
                psi_d = 0, psi_m = 0)                                # effect of treatment (log HR)
scen = list(
  # S1: no effect, all confounding measured -> estimated RD should be ~0 and match the truth
  S1_null            = base_par,
  # S2: HR 0.7 for the outcome after treatment initiation, all confounding measured -> should recover the (negative) true RD
  S2_protective      = modifyList(base_par, list(psi_d = log(0.7))),
  # S3: no effect but an UNMEASURED confounder U -> shows the direction and size of bias
  S3_null_U_confound = modifyList(base_par, list(aU = -0.5, dU = 0.4, mU = 0.5)))
p = scen[[scenario]]
