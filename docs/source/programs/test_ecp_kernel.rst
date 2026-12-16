.. _test_ecp_kernel: 
 
.. program:: test_ecp_kernel 
 
=============== 
test_ecp_kernel 
=============== 
 
 
 
 
 Unit checks of the factored ECP kernel: $s_\lambda = i_\lambda(z) e^{-z}$ 
 and the $G^{lm}_{\lambda\mu p}$ table of $module\ ecp\_integrals$. 
  
 Every line is machine readable: 
  
     INFO <key> <value>   configuration and measured maxima 
     FAIL <check> <detail>   one per failed check 
  
 and the program exits with status 1 when any check failed, so a bats 
 file can assert a zero exit status. `FAIL` lines start at column 1 on 
 purpose: the acceptance check counts `^FAIL`. 
  
 After the checks it ALWAYS prints the three matrices of the EZFIO in 
 use as 
  
     ECPL  i j value 
     ECPNL i j value 
     ECP   i j value 
  
 in `test_ecp`'s exact field widths, so that ONE invocation under the 
 standard calling convention -- `qp_run test_ecp_kernel <ezfio>` -- is 
 both the self-check and the golden diff of acceptance B. There is no 
 output mode: under `qp_run <prog> <ezfio>` the first command-line 
 argument IS the EZFIO directory, so a mode keyed on argv(1) is 
 unreachable by construction (an earlier version of this program had 
 exactly that defect: `qp_run test_ecp_kernel dump` made the EZFIO 
 layer read the directory named `dump` and die, and a direct binary 
 call with `dump` printed no tagged line at all). The rule: a 
 conditional output mode in a QP program may key on an EZFIO keyword 
 or on the environment, never on argv. 
  
 The one optional diagnostic keys on the ENVIRONMENT: with 
 `ECP_GOLDEN=<file>` exported, the tagged run also compares its two 
 matrices with that golden fixture and prints the classification table 
 of the spec's task 6 -- the worst 20 elements, each with |d| next to 
 2 alpha |A'-C| and alpha A'^2 and the AO / centre indices. It only 
 ADDS `INFO` lines, so a diff never sees it. 
  
 The Lebedev rule comes from the utils providers 
 ($theta\_/phi\_/weights\_angular\_integration\_lebedev$, in degrees), 
 raised from the DFT default (degree 15) to degree 21 = 170 points, 
 which covers $gdeg = 18$ (cu) and $20$ (i). Nothing else in the tree 
 reads that degree. 
  
 $G$ itself is analytic (the moved legacy $bigI$) or a product rule, 
 so it has no degree limit; the rule only serves the independent 
 quadrature check, which skips the entries above its degree and 
 reports how far it reached. 
 The entry-by-entry comparison with the legacy $bigI$ of 
 $pseudopot.f90$ -- the real check of the move, and the only one that 
 could reach $|p|+l+\lambda > 21$ -- was removed with that file 
 (`ecp_check_g_legacy`). Above degree 21 what is left is the 
 $\lambda=\mu=0$ closed form, the exact zeros, the symmetry of the 
 nine sign branches, and the same-centre closed forms. 
 
 Calls: 
 
 .. hlist:: 
    :columns: 3 
 
    * :c:func:`ecp_kernel_run` 
    * :c:func:`ecp_set_lebedev_21` 
    * :c:func:`ecp_tagged_dump` 
 
 Touches: 
 
 .. hlist:: 
    :columns: 3 
 
    * :c:data:`degree_max_integration_lebedev` 
