.. _module_davidson_keywords: 
 
.. program:: davidson_keywords 
 
.. default-role:: option 
 
=================
davidson_keywords
=================

Keywords of the Davidson diagonalization, read from the |EZFIO|
database:

* `n_states_diag`: the number of states diagonalized, a fraction of
  `n_states`
* `threshold_davidson` and `threshold_nonsym_davidson`: the
  convergence thresholds of the symmetric and of the non symmetric
  Davidson algorithm, when `threshold_davidson_from_pt2` is |false|
* `threshold_davidson_from_pt2`: when |true|, the threshold is set to
  :math:`E_{\text{rPT2}} \times` `threshold_davidson_from_pt2`
* `disk_based_davidson`: when |true|, a memory-mapped file may be
  used to store the Davidson vectors if not enough RAM is available
* `davidson_sze_max`: the number of micro-iterations before
  re-contracting
* `state_following`, `only_expected_s2`, `csf_based`,
  `n_det_max_full`: behavior options of the diagonalization
 
 
 
EZFIO parameters 
---------------- 
 
.. option:: threshold_davidson
 
    Thresholds of Davidson's algorithm if threshold_davidson_from_pt2 is false.
 
    Default: 1.e-10
 
.. option:: threshold_nonsym_davidson
 
    Thresholds of non-symetric Davidson's algorithm
 
    Default: 1.e-10
 
.. option:: davidson_sze_max
 
    Number of micro-iterations before re-contracting
 
    Default: 15
 
.. option:: state_following
 
    If |true|, the states are re-ordered to match the input states
 
    Default: False
 
.. option:: disk_based_davidson
 
    If |true|, a memory-mapped file may be used to store the W and S2 vectors if not enough RAM is availabl
 
    Default: True
 
.. option:: n_states_diag
 
    Controls the number of states to consider during the Davdison diagonalization. The number of states is n_states * n_states_diag
 
    Default: 4
 
.. option:: n_det_max_full
 
    Maximum number of determinants where |H| is fully diagonalized
 
    Default: 1000
 
.. option:: store_h
 
    If |true|, build a stored sparse H once per Davidson call (both the Cholesky and the map/four-index integral representations build it) and replay it for the remaining applies of the call. The default scratch is a disk file under <EZFIO>/work/.
 
    Default: False
 
.. option:: store_h_file
 
    Format R stored-Hamiltonian file replayed by the |store_h| store. Empty selects the default scratch file <EZFIO>/work/store_h.fmtR (a disk file under the EZFIO's work/, not RAM-only). The file is valid for its determinant set and integral representation (the header carries a representation tag and a determinant-set fingerprint) and is rewritten whenever the store is rebuilt. An MO orbital rotation at fixed determinants is not detected -- delete the file after one.
 
 
.. option:: store_h_io
 
    IO tier of the |store_h| store file, default file included: 0 = buf (positioned reads on a buffered descriptor, the default), 1 = mmap (one read-only mapping of the whole file), 2 = direct (the same reads with O_DIRECT on 4 KiB aligned buffers).
 
 
.. option:: threshold_davidson_from_pt2
 
    Thresholds of Davidson's algorithm is set to E(rPT2)*threshold_davidson_from_pt2
 
    Default: false
 
.. option:: only_expected_s2
 
    If |true|, use filter out all vectors with bad |S^2| values
 
    Default: True
 
.. option:: csf_based
 
    If |true|, use the CSF-based algorithm. Keeps only vectors with expected_s2
 
    Default: False
 
 
Providers 
--------- 
 
.. c:var:: int n_states_diag


    File : :file:`davidson_keywords/input.irp.f`

    .. code:: fortran

        integer	:: n_states_diag	


    Number of states to consider during the Davdison diagonalization

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ezfio_filename`
       * :c:data:`mpi_master`
       * :c:data:`n_states`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ci_electronic_energy`
       * :c:data:`ci_energy`

 
.. c:var:: char store_h_file


    File : :file:`davidson_keywords/input.irp.f`

    .. code:: fortran

        character*(256)	:: store_h_file	


    Format R stored-Hamiltonian file replayed by |store_h|. Empty selects
    the default scratch file <EZFIO>/work/store_h.fmtR (a disk file under
    the EZFIO's work/, not RAM-only). The file is valid for its
    determinant set and integral representation (header representation tag
    and determinant-set fingerprint); an MO orbital rotation at fixed
    determinants is not detected -- delete the file after one.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ezfio_filename`
       * :c:data:`mpi_master`


 
.. c:var:: int store_h_io


    File : :file:`davidson_keywords/input.irp.f`

    .. code:: fortran

        integer	:: store_h_io	


    IO tier of the |store_h| store file (default file included):
    0 = buf, 1 = mmap, 2 = direct.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ezfio_filename`
       * :c:data:`mpi_master`


 
.. c:var:: double threshold_davidson_pt2


    File : :file:`davidson_keywords/usef.irp.f`

    .. code:: fortran

        double precision	:: threshold_davidson_pt2	


    Threshold of Davidson's algorithm, using PT2 as a guide

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`threshold_davidson`


