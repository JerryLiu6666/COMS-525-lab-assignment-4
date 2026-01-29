## Overview

This lab experiment I used python code to get:

1. Exact (closed-form) solution  
2. Forward Euler numerical method  
3. Time when population reaches K/2  

## Parameters Used

For the numerical experiment:
- r = 0.5  
- K = 100  
- P₀ = 10  
- Time interval: [0, 20]  
- Euler steps: 200  

---

## Implemented Functions

Computes the closed-form logistic solution:

\[
P(t) = \frac{K}{1 + \frac{K-P_0}{P_0}e^{-rt}}
\]

Function:

'''python'''
logistic_exact(t_values, r, K, P0)
