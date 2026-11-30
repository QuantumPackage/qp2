.. _module_mo_two_e_ints: 
 
.. program:: mo_two_e_ints 
 
.. default-role:: option 
 
==================
mo_two_e_ints
==================

This module computes and manages molecular orbital (MO) two-electron integrals.

The module implements several algorithms and optimization strategies for handling
the large number of two-electron integrals that arise in quantum chemical calculations.

Key Features
------------

1. **Convention Awareness**: 
   - AO integrals use the chemists' convention: (ik|jl) = (11|22)
   - MO integrals use the physicist's convention: <ij|kl> = <12|12>

2. **Efficient Storage**: Two-electron integrals are stored in a sparse map structure
   to minimize memory usage, as most integrals are zero due to symmetry and
   selection rules.

3. **Specialized Dense Arrays**:

   For integrals with 2 identical indices such as <ij|ik> and <ij|jk>,
   dedicated dense arrays are maintained to accelerate computations
   involving single excitations. These arrays significantly improve
   performance for CI calculations that frequently compute single
   excitation amplitudes.

4. **Multi-Level Caching System**:
   - Implements a sophisticated cache mechanism for frequently accessed integrals
   - Cache size is configurable via ``mo_integrals_cache_shift`` parameter
   - Automatically manages memory usage while maximizing hit rates for common integrals
   - Reduces redundant computations and improves overall performance

5. **Multiple Computation Strategies**:
   - Direct AO-to-MO transformation using DGEMM operations
   - Sparse transformation methods for memory-efficient calculation
   - Cholesky decomposition for large-scale calculations

6. **Hardware Acceleration**:
   - GPU acceleration support for faster computation
   - Multi-threading with OpenMP
   - Optimized memory access patterns

7. **Flexible Configuration**:
   - Configurable integral thresholds for pruning negligible values
   - Adjustable cache sizes for optimal performance
   - Support for both single and double precision

8. **I/O Options**:
   - Read/write integrals from/to disk for memory-constrained environments
   - Integration with Cholesky decompositions for enhanced efficiency

Implementation Details
----------------------

The module provides several key routines:

- ``get_two_e_integral(i,j,k,l,mo_integrals_map)``: Fetches a specific MO integral
- ``mo_two_e_integral(i,j,k,l)``: Direct access to MO integrals
- ``mo_two_e_integrals_jj``, ``mo_two_e_integrals_jj_exchange``, ``mo_two_e_integrals_jj_anti``: Specialized routines for 2-index integrals
- ``big_array_exchange_integrals`` and ``big_array_coulomb_integrals``: 3-index arrays for efficient exchange and Coulomb integrals computation

Storage Format
--------------

Integrals are stored in a sparse map data structure optimized for:
- Memory efficiency by storing only non-zero integrals
- Fast lookup of integrals by their 4-index notation
- Support for both symmetric and antisymmetric integral combinations
- Integration with multi-level caching for frequently accessed integrals

The caching system automatically manages memory usage while maximizing hit rates for common integrals,
reducing redundant computations and improving overall performance. The cache size can be adjusted via
the ``mo_integrals_cache_shift`` parameter in the EZFIO configuration.

The module automatically determines the most efficient computation strategy based on:
- Available memory (``qp_max_mem``)
- System architecture (CPU/GPU)
- Configuration settings (``do_mo_cholesky``, ``mo_integrals_threshold``)

Cholesky Decomposition
----------------------

When ``do_mo_cholesky`` is enabled, the module uses Cholesky decomposition to:
- Reduce memory footprint for large systems
- Enable faster integral evaluation in CI calculations
- Support efficient handling of the large number of integrals in correlated wavefunction methods

Usage Example
-------------

To use the two-electron integrals in your code:

.. code-block:: fortran

   ! Get a specific 4-index MO integral
   double precision :: integral_value
   integral_value = mo_two_e_integral(i, j, k, l)

   ! Or use the map-based approach for more control
   integral_value = get_two_e_integral(i, j, k, l, mo_integrals_map)

The module is automatically initialized during the configuration process and
provides the integrals as part of the standard quantum package environment.



 
 
 
EZFIO parameters 
---------------- 
 
.. option:: do_mo_cholesky
 
    Use Cholesky decomposition of MO integrals in CI calculations
 
    Default: False
 
.. option:: io_mo_cholesky
 
    Read/Write |MO| Cholesky integrals from/to disk [ Write | Read | None ]
 
    Default: None
 
.. option:: io_mo_two_e_integrals
 
    Read/Write |MO| integrals from/to disk [ Write | Read | None ]
 
    Default: None
 
.. option:: mo_integrals_cache_shift
 
    Adjusts the size of the MO integrals cache. 2: 2KB, 3: 32KB, 4: 512KB, 5: 8MB, 6: 128MB, 7: 2GB, 8: 32GB, 9: 512GB
 
    Default: 7
 
.. option:: mo_integrals_threshold
 
    If | <ij|kl> | < `mo_integrals_threshold` then <ij|kl> is zero
 
    Default: 1.e-15
 
.. option:: io_mo_two_e_integrals_erf
 
    Read/Write MO integrals with the long range interaction from/to disk [    Write | Read | None ]
 
    Default: None
 
.. option:: mo_cholesky_double
 
    Use double precision to build integrals from Cholesky vectors
 
    Default: True
 
 
Providers 
--------- 
 
.. c:var:: bool all_mo_integrals


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        logical	:: all_mo_integrals	


    Used to provide everything needed before using MO integrals
    PROVIDE all_mo_integrals

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`big_array_coulomb_integrals`
       * :c:data:`big_array_coulomb_integrals`
       * :c:data:`gpu_integral_buffer1`
       * :c:data:`gpu_integral_buffer1`
       * :c:data:`mo_integrals_cache`
       * :c:data:`mo_one_e_integrals`
       * :c:data:`mo_two_e_integrals_in_map`
       * :c:data:`mo_two_e_integrals_jj`
       * :c:data:`mo_two_e_integrals_jj`
       * :c:data:`mo_two_e_integrals_jj`
       * :c:data:`pair_cache`
       * :c:data:`pair_cache_mb`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ci_electronic_energy`
       * :c:data:`h_matrix_all_dets`
       * :c:data:`h_matrix_cas`
       * :c:data:`h_matrix_diag_all_dets`
       * :c:data:`psi_energy_two_e_trans`

 
.. c:var:: bool banned_excitation


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        logical, allocatable	:: banned_excitation	(mo_num,mo_num)
        logical	:: use_banned_excitation	


    If true, the excitation is banned in the selection. Useful with local MOs.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`core_fock_operator`
       * :c:data:`mo_two_e_integrals_jj`

 
.. c:var:: double big_array_coulomb_integrals


    File : :file:`mo_two_e_ints/integrals_3_index.irp.f`

    .. code:: fortran

        double precision, allocatable	:: big_array_coulomb_integrals	(mo_num,mo_num,mo_num)
        double precision, allocatable	:: big_array_exchange_integrals	(mo_num,mo_num,mo_num)


    big_array_coulomb_integrals(j,i,k)  = <ij|kj> = (ik|jj)
    
    big_array_exchange_integrals(j,i,k) = <ij|jk> = (ij|kj)

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`blas_handle`
       * :c:data:`cholesky_mo_num`
       * :c:data:`cholesky_mo_transp`
       * :c:data:`do_mo_cholesky`
       * :c:data:`gpu_num`
       * :c:data:`mo_integrals_map`
       * :c:data:`mo_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`all_mo_integrals`
       * :c:data:`core_fock_operator`
       * :c:data:`fock_operator_closed_shell_ref_bitmask`
       * :c:data:`fock_wee_closed_shell`
       * :c:data:`h_core_ri`
       * :c:data:`h_matrix_all_dets`
       * :c:data:`h_matrix_cas`
       * :c:data:`h_matrix_diag_all_dets`
       * :c:data:`mo_two_e_integrals_jj`
       * :c:data:`psi_energy_two_e_trans`

 
.. c:var:: double big_array_exchange_integrals


    File : :file:`mo_two_e_ints/integrals_3_index.irp.f`

    .. code:: fortran

        double precision, allocatable	:: big_array_coulomb_integrals	(mo_num,mo_num,mo_num)
        double precision, allocatable	:: big_array_exchange_integrals	(mo_num,mo_num,mo_num)


    big_array_coulomb_integrals(j,i,k)  = <ij|kj> = (ik|jj)
    
    big_array_exchange_integrals(j,i,k) = <ij|jk> = (ij|kj)

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`blas_handle`
       * :c:data:`cholesky_mo_num`
       * :c:data:`cholesky_mo_transp`
       * :c:data:`do_mo_cholesky`
       * :c:data:`gpu_num`
       * :c:data:`mo_integrals_map`
       * :c:data:`mo_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`all_mo_integrals`
       * :c:data:`core_fock_operator`
       * :c:data:`fock_operator_closed_shell_ref_bitmask`
       * :c:data:`fock_wee_closed_shell`
       * :c:data:`h_core_ri`
       * :c:data:`h_matrix_all_dets`
       * :c:data:`h_matrix_cas`
       * :c:data:`h_matrix_diag_all_dets`
       * :c:data:`mo_two_e_integrals_jj`
       * :c:data:`psi_energy_two_e_trans`

 
.. c:var:: double cholesky_mo


    File : :file:`mo_two_e_ints/cholesky.irp.f`

    .. code:: fortran

        double precision, allocatable	:: cholesky_mo	(mo_num,mo_num,cholesky_mo_num)


    Cholesky vectors in MO basis

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`cholesky_mo_num`
       * :c:data:`cholesky_mo_transp`
       * :c:data:`mo_num`


 
.. c:var:: int cholesky_mo_num


    File : :file:`mo_two_e_ints/cholesky.irp.f`

    .. code:: fortran

        integer(size_t)	:: cholesky_mo_num	
        integer(size_t), allocatable	:: cholesky_mo_num_split	(1:5)


    Number of Cholesky vectors in MO basis

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`cholesky_ao_num`
       * :c:data:`ezfio_work_dir`
       * :c:data:`read_mo_cholesky`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`big_array_coulomb_integrals`
       * :c:data:`cholesky_mo`
       * :c:data:`cholesky_mo_sp`
       * :c:data:`cholesky_mo_transp`
       * :c:data:`cholesky_mo_transp_sp`
       * :c:data:`cholesky_mo_transp_sp_d`
       * :c:data:`cholesky_semi_mo_transp_simple`
       * :c:data:`core_fock_operator`
       * :c:data:`mo_integrals_cache`
       * :c:data:`mo_two_e_integrals_in_map`
       * :c:data:`mo_two_e_integrals_jj`

 
.. c:var:: int cholesky_mo_num_split


    File : :file:`mo_two_e_ints/cholesky.irp.f`

    .. code:: fortran

        integer(size_t)	:: cholesky_mo_num	
        integer(size_t), allocatable	:: cholesky_mo_num_split	(1:5)


    Number of Cholesky vectors in MO basis

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`cholesky_ao_num`
       * :c:data:`ezfio_work_dir`
       * :c:data:`read_mo_cholesky`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`big_array_coulomb_integrals`
       * :c:data:`cholesky_mo`
       * :c:data:`cholesky_mo_sp`
       * :c:data:`cholesky_mo_transp`
       * :c:data:`cholesky_mo_transp_sp`
       * :c:data:`cholesky_mo_transp_sp_d`
       * :c:data:`cholesky_semi_mo_transp_simple`
       * :c:data:`core_fock_operator`
       * :c:data:`mo_integrals_cache`
       * :c:data:`mo_two_e_integrals_in_map`
       * :c:data:`mo_two_e_integrals_jj`

 
.. c:var:: float cholesky_mo_sp


    File : :file:`mo_two_e_ints/cholesky.irp.f`

    .. code:: fortran

        real, allocatable	:: cholesky_mo_sp	(mo_num,mo_num,cholesky_mo_num)


    Cholesky vectors in MO basis in stored in single precision

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`cholesky_mo_num`
       * :c:data:`cholesky_mo_transp_sp`
       * :c:data:`mo_num`


 
.. c:var:: double cholesky_mo_transp


    File : :file:`mo_two_e_ints/cholesky.irp.f`

    .. code:: fortran

        double precision, allocatable	:: cholesky_mo_transp	(cholesky_mo_num,mo_num,mo_num)
        type(gpu_double3), allocatable	:: cholesky_mo_transp_d	(0:gpu_num)


    Cholesky vectors in MO basis. Warning: it is transposed wrt cholesky_ao:
    
    - cholesky_ao        is (ao_num^2 x cholesky_ao_num)
    
    - cholesky_mo_transp is (cholesky_mo_num x mo_num^2)

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`blas_handle`
       * :c:data:`cholesky_ao_num`
       * :c:data:`cholesky_mo_num`
       * :c:data:`ezfio_work_dir`
       * :c:data:`gpu_num`
       * :c:data:`human_quiet`
       * :c:data:`mo_coef`
       * :c:data:`mo_num`
       * :c:data:`read_mo_cholesky`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`big_array_coulomb_integrals`
       * :c:data:`cholesky_mo`
       * :c:data:`cholesky_mo_transp_sp`
       * :c:data:`cholesky_semi_mo_transp_simple`
       * :c:data:`core_fock_operator`
       * :c:data:`mo_integrals_cache`
       * :c:data:`mo_two_e_integrals_in_map`
       * :c:data:`mo_two_e_integrals_jj`

 
.. c:var:: int cholesky_mo_transp_d


    File : :file:`mo_two_e_ints/cholesky.irp.f`

    .. code:: fortran

        double precision, allocatable	:: cholesky_mo_transp	(cholesky_mo_num,mo_num,mo_num)
        type(gpu_double3), allocatable	:: cholesky_mo_transp_d	(0:gpu_num)


    Cholesky vectors in MO basis. Warning: it is transposed wrt cholesky_ao:
    
    - cholesky_ao        is (ao_num^2 x cholesky_ao_num)
    
    - cholesky_mo_transp is (cholesky_mo_num x mo_num^2)

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`blas_handle`
       * :c:data:`cholesky_ao_num`
       * :c:data:`cholesky_mo_num`
       * :c:data:`ezfio_work_dir`
       * :c:data:`gpu_num`
       * :c:data:`human_quiet`
       * :c:data:`mo_coef`
       * :c:data:`mo_num`
       * :c:data:`read_mo_cholesky`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`big_array_coulomb_integrals`
       * :c:data:`cholesky_mo`
       * :c:data:`cholesky_mo_transp_sp`
       * :c:data:`cholesky_semi_mo_transp_simple`
       * :c:data:`core_fock_operator`
       * :c:data:`mo_integrals_cache`
       * :c:data:`mo_two_e_integrals_in_map`
       * :c:data:`mo_two_e_integrals_jj`

 
.. c:var:: float cholesky_mo_transp_sp


    File : :file:`mo_two_e_ints/cholesky.irp.f`

    .. code:: fortran

        real, allocatable	:: cholesky_mo_transp_sp	(cholesky_mo_num,mo_num,mo_num)


    Cholesky vectors in MO basis in s. Warning: it is transposed wrt cholesky_ao:
    
    - cholesky_ao        is (ao_num^2 x cholesky_ao_num)
    
    - cholesky_mo_transp is (cholesky_mo_num x mo_num^2)

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`cholesky_mo_num`
       * :c:data:`cholesky_mo_transp`
       * :c:data:`mo_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`cholesky_mo_sp`
       * :c:data:`cholesky_mo_transp_sp_d`
       * :c:data:`core_fock_operator`
       * :c:data:`mo_two_e_integrals_jj`

 
.. c:var:: int cholesky_mo_transp_sp_d


    File : :file:`mo_two_e_ints/cholesky.irp.f`

    .. code:: fortran

        type(gpu_real3), allocatable	:: cholesky_mo_transp_sp_d	(0:gpu_num)


    Cholesky vectors in MO basis, on GPU, single precision.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`cholesky_mo_num`
       * :c:data:`cholesky_mo_transp_sp`
       * :c:data:`gpu_num`
       * :c:data:`mo_num`


 
.. c:var:: double cholesky_semi_mo_transp_simple


    File : :file:`mo_two_e_ints/cholesky.irp.f`

    .. code:: fortran

        double precision, allocatable	:: cholesky_semi_mo_transp_simple	(cholesky_mo_num,ao_num,mo_num)


    Cholesky vectors in MO basis

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`cholesky_mo_num`
       * :c:data:`cholesky_mo_transp`
       * :c:data:`mo_coef_transp`
       * :c:data:`mo_num`


 
.. c:var:: double core_energy


    File : :file:`mo_two_e_ints/core_quantities.irp.f`

    .. code:: fortran

        double precision	:: core_energy	


    energy from the core : contains all core-core contributions

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`list_core`
       * :c:data:`mo_one_e_integrals`
       * :c:data:`mo_two_e_integrals_jj`
       * :c:data:`n_core_orb`
       * :c:data:`nuclear_repulsion`


 
.. c:var:: double core_energy_erf


    File : :file:`mo_two_e_ints/core_quantities_erf.irp.f`

    .. code:: fortran

        double precision	:: core_energy_erf	


    energy from the core : contains all core-core contributionswith the erf interaction

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`list_core`
       * :c:data:`mo_two_e_int_erf_jj`
       * :c:data:`n_core_orb`
       * :c:data:`nuclear_repulsion`


 
.. c:var:: double core_fock_operator


    File : :file:`mo_two_e_ints/core_quantities.irp.f`

    .. code:: fortran

        double precision, allocatable	:: core_fock_operator	(mo_num,mo_num)


    this is the contribution to the Fock operator from the core electrons

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`banned_excitation`
       * :c:data:`big_array_coulomb_integrals`
       * :c:data:`cholesky_mo_num`
       * :c:data:`cholesky_mo_transp`
       * :c:data:`cholesky_mo_transp_sp`
       * :c:data:`do_mo_cholesky`
       * :c:data:`list_act`
       * :c:data:`list_core`
       * :c:data:`mo_cholesky_double`
       * :c:data:`mo_integrals_cache`
       * :c:data:`mo_integrals_cache_min`
       * :c:data:`mo_integrals_cache_shift`
       * :c:data:`mo_integrals_map`
       * :c:data:`mo_num`
       * :c:data:`mo_two_e_integrals_in_map`
       * :c:data:`n_act_orb`
       * :c:data:`n_core_orb`


 
.. c:var:: double core_fock_operator_erf


    File : :file:`mo_two_e_ints/core_quantities_erf.irp.f`

    .. code:: fortran

        double precision, allocatable	:: core_fock_operator_erf	(mo_num,mo_num)


    this is the contribution to the Fock operator from the core electrons with the erf interaction

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`list_act`
       * :c:data:`list_core`
       * :c:data:`mo_integrals_erf_cache`
       * :c:data:`mo_integrals_erf_cache_min`
       * :c:data:`mo_integrals_erf_map`
       * :c:data:`mo_num`
       * :c:data:`mo_two_e_integrals_erf_in_map`
       * :c:data:`n_act_orb`
       * :c:data:`n_core_orb`


 
.. c:var:: int gpu_integral_buffer1


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        type(gpu_double1), allocatable	:: gpu_integral_buffer1	(0:nproc_max)
        type(gpu_real1), allocatable	:: gpu_integral_buffer_sp1	(0:nproc_max)
        type(gpu_double2), allocatable	:: gpu_integral_buffer2	(0:nproc_max)
        type(gpu_real2), allocatable	:: gpu_integral_buffer_sp2	(0:nproc_max)


    Temporary buffers for gpu_dgemv

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`gpu_num`
       * :c:data:`mo_num`
       * :c:data:`nproc_max`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`all_mo_integrals`

 
.. c:var:: int gpu_integral_buffer2


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        type(gpu_double1), allocatable	:: gpu_integral_buffer1	(0:nproc_max)
        type(gpu_real1), allocatable	:: gpu_integral_buffer_sp1	(0:nproc_max)
        type(gpu_double2), allocatable	:: gpu_integral_buffer2	(0:nproc_max)
        type(gpu_real2), allocatable	:: gpu_integral_buffer_sp2	(0:nproc_max)


    Temporary buffers for gpu_dgemv

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`gpu_num`
       * :c:data:`mo_num`
       * :c:data:`nproc_max`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`all_mo_integrals`

 
.. c:var:: int gpu_integral_buffer_sp1


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        type(gpu_double1), allocatable	:: gpu_integral_buffer1	(0:nproc_max)
        type(gpu_real1), allocatable	:: gpu_integral_buffer_sp1	(0:nproc_max)
        type(gpu_double2), allocatable	:: gpu_integral_buffer2	(0:nproc_max)
        type(gpu_real2), allocatable	:: gpu_integral_buffer_sp2	(0:nproc_max)


    Temporary buffers for gpu_dgemv

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`gpu_num`
       * :c:data:`mo_num`
       * :c:data:`nproc_max`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`all_mo_integrals`

 
.. c:var:: int gpu_integral_buffer_sp2


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        type(gpu_double1), allocatable	:: gpu_integral_buffer1	(0:nproc_max)
        type(gpu_real1), allocatable	:: gpu_integral_buffer_sp1	(0:nproc_max)
        type(gpu_double2), allocatable	:: gpu_integral_buffer2	(0:nproc_max)
        type(gpu_real2), allocatable	:: gpu_integral_buffer_sp2	(0:nproc_max)


    Temporary buffers for gpu_dgemv

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`gpu_num`
       * :c:data:`mo_num`
       * :c:data:`nproc_max`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`all_mo_integrals`

 
.. c:var:: double h_core_ri


    File : :file:`mo_two_e_ints/core_quantities.irp.f`

    .. code:: fortran

        double precision, allocatable	:: h_core_ri	(mo_num,mo_num)


    Core Hamiltonian with 3-index exchange integrals:
    
    :math:`\tilde{h}{pq} = h_{pq} - \frac{1}{2}\sum_{k} g(pk,kq)` 

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`big_array_coulomb_integrals`
       * :c:data:`mo_num`
       * :c:data:`mo_one_e_integrals`


 
.. c:var:: double int_erf_3_index


    File : :file:`mo_two_e_ints/ints_erf_3_index.irp.f`

    .. code:: fortran

        double precision, allocatable	:: int_erf_3_index	(mo_num,mo_num,mo_num)
        double precision, allocatable	:: int_erf_3_index_exc	(mo_num,mo_num,mo_num)


    int_erf_3_index(i,j)     = <ij|ij> = (ii|jj) with the erf interaction
    
    int_erf_3_index_exc(i,j) = <ij|ji> = (ij|ij) with the erf interaction

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_integrals_erf_cache`
       * :c:data:`mo_integrals_erf_cache_min`
       * :c:data:`mo_integrals_erf_map`
       * :c:data:`mo_num`
       * :c:data:`mo_two_e_integrals_erf_in_map`


 
.. c:var:: double int_erf_3_index_exc


    File : :file:`mo_two_e_ints/ints_erf_3_index.irp.f`

    .. code:: fortran

        double precision, allocatable	:: int_erf_3_index	(mo_num,mo_num,mo_num)
        double precision, allocatable	:: int_erf_3_index_exc	(mo_num,mo_num,mo_num)


    int_erf_3_index(i,j)     = <ij|ij> = (ii|jj) with the erf interaction
    
    int_erf_3_index_exc(i,j) = <ij|ji> = (ij|ij) with the erf interaction

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_integrals_erf_cache`
       * :c:data:`mo_integrals_erf_cache_min`
       * :c:data:`mo_integrals_erf_map`
       * :c:data:`mo_num`
       * :c:data:`mo_two_e_integrals_erf_in_map`


 
.. c:var:: double mo_integrals_cache


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_integrals_cache	(0_8:mo_integrals_cache_size_8)


    Cache of MO integrals for fast access

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`cholesky_mo_num`
       * :c:data:`cholesky_mo_transp`
       * :c:data:`do_mo_cholesky`
       * :c:data:`gpu_num`
       * :c:data:`mo_integrals_cache_min`
       * :c:data:`mo_integrals_cache_shift`
       * :c:data:`mo_integrals_map`
       * :c:data:`mo_two_e_integrals_in_map`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`all_mo_integrals`
       * :c:data:`core_fock_operator`
       * :c:data:`mo_two_e_integrals_jj`

 
.. c:var:: int mo_integrals_cache_max


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        integer(size_t)	:: mo_integrals_cache_min	
        integer(size_t)	:: mo_integrals_cache_max	
        integer	:: mo_integrals_cache_size	
        integer*8	:: mo_integrals_cache_size_8	


    Min and max values of the MOs for which the integrals are in the cache

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`elec_alpha_num`
       * :c:data:`human_quiet`
       * :c:data:`mo_integrals_cache_shift`
       * :c:data:`mo_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`core_fock_operator`
       * :c:data:`mo_integrals_cache`
       * :c:data:`mo_two_e_integrals_jj`

 
.. c:var:: int mo_integrals_cache_min


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        integer(size_t)	:: mo_integrals_cache_min	
        integer(size_t)	:: mo_integrals_cache_max	
        integer	:: mo_integrals_cache_size	
        integer*8	:: mo_integrals_cache_size_8	


    Min and max values of the MOs for which the integrals are in the cache

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`elec_alpha_num`
       * :c:data:`human_quiet`
       * :c:data:`mo_integrals_cache_shift`
       * :c:data:`mo_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`core_fock_operator`
       * :c:data:`mo_integrals_cache`
       * :c:data:`mo_two_e_integrals_jj`

 
.. c:var:: int mo_integrals_cache_size


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        integer(size_t)	:: mo_integrals_cache_min	
        integer(size_t)	:: mo_integrals_cache_max	
        integer	:: mo_integrals_cache_size	
        integer*8	:: mo_integrals_cache_size_8	


    Min and max values of the MOs for which the integrals are in the cache

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`elec_alpha_num`
       * :c:data:`human_quiet`
       * :c:data:`mo_integrals_cache_shift`
       * :c:data:`mo_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`core_fock_operator`
       * :c:data:`mo_integrals_cache`
       * :c:data:`mo_two_e_integrals_jj`

 
.. c:var:: long mo_integrals_cache_size_8


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        integer(size_t)	:: mo_integrals_cache_min	
        integer(size_t)	:: mo_integrals_cache_max	
        integer	:: mo_integrals_cache_size	
        integer*8	:: mo_integrals_cache_size_8	


    Min and max values of the MOs for which the integrals are in the cache

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`elec_alpha_num`
       * :c:data:`human_quiet`
       * :c:data:`mo_integrals_cache_shift`
       * :c:data:`mo_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`core_fock_operator`
       * :c:data:`mo_integrals_cache`
       * :c:data:`mo_two_e_integrals_jj`

 
.. c:var:: double mo_integrals_erf_cache


    File : :file:`mo_two_e_ints/map_integrals_erf.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_integrals_erf_cache	(0:64*64*64*64)


    Cache of |MO| integrals for fast access

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_integrals_erf_cache_min`
       * :c:data:`mo_integrals_erf_map`
       * :c:data:`mo_two_e_integrals_erf_in_map`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`core_fock_operator_erf`
       * :c:data:`int_erf_3_index`
       * :c:data:`mo_two_e_int_erf_jj`

 
.. c:var:: int mo_integrals_erf_cache_max


    File : :file:`mo_two_e_ints/map_integrals_erf.irp.f`

    .. code:: fortran

        integer(size_t)	:: mo_integrals_erf_cache_min	
        integer(size_t)	:: mo_integrals_erf_cache_max	


    Min and max values of the MOs for which the integrals are in the cache

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`elec_alpha_num`
       * :c:data:`mo_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`core_fock_operator_erf`
       * :c:data:`int_erf_3_index`
       * :c:data:`mo_integrals_erf_cache`
       * :c:data:`mo_two_e_int_erf_jj`

 
.. c:var:: int mo_integrals_erf_cache_min


    File : :file:`mo_two_e_ints/map_integrals_erf.irp.f`

    .. code:: fortran

        integer(size_t)	:: mo_integrals_erf_cache_min	
        integer(size_t)	:: mo_integrals_erf_cache_max	


    Min and max values of the MOs for which the integrals are in the cache

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`elec_alpha_num`
       * :c:data:`mo_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`core_fock_operator_erf`
       * :c:data:`int_erf_3_index`
       * :c:data:`mo_integrals_erf_cache`
       * :c:data:`mo_two_e_int_erf_jj`

 
.. c:var:: int mo_integrals_erf_map


    File : :file:`mo_two_e_ints/map_integrals_erf.irp.f`

    .. code:: fortran

        type(map_type)	:: mo_integrals_erf_map	


    |MO| integrals

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`core_fock_operator_erf`
       * :c:data:`int_erf_3_index`
       * :c:data:`mo_integrals_erf_cache`
       * :c:data:`mo_two_e_int_erf_jj`
       * :c:data:`mo_two_e_integrals_erf_in_map`

 
.. c:var:: int mo_integrals_map


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        type(map_type)	:: mo_integrals_map	


    MO integrals

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`human_quiet`
       * :c:data:`mo_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`big_array_coulomb_integrals`
       * :c:data:`core_fock_operator`
       * :c:data:`h_matrix_all_dets`
       * :c:data:`h_matrix_cas`
       * :c:data:`h_matrix_diag_all_dets`
       * :c:data:`mo_integrals_cache`
       * :c:data:`mo_two_e_integrals_in_map`
       * :c:data:`mo_two_e_integrals_jj`
       * :c:data:`psi_energy_two_e_trans`

 
.. c:var:: double mo_two_e_int_erf_jj


    File : :file:`mo_two_e_ints/mo_bi_integrals_erf.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_two_e_int_erf_jj	(mo_num,mo_num)
        double precision, allocatable	:: mo_two_e_int_erf_jj_exchange	(mo_num,mo_num)
        double precision, allocatable	:: mo_two_e_int_erf_jj_anti	(mo_num,mo_num)


    mo_two_e_integrals_jj(i,j) = J_ij
    mo_two_e_integrals_jj_exchange(i,j) = K_ij
    mo_two_e_integrals_jj_anti(i,j) = J_ij - K_ij

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_integrals_erf_cache`
       * :c:data:`mo_integrals_erf_cache_min`
       * :c:data:`mo_integrals_erf_map`
       * :c:data:`mo_num`
       * :c:data:`mo_two_e_integrals_erf_in_map`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`core_energy_erf`

 
.. c:var:: double mo_two_e_int_erf_jj_anti


    File : :file:`mo_two_e_ints/mo_bi_integrals_erf.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_two_e_int_erf_jj	(mo_num,mo_num)
        double precision, allocatable	:: mo_two_e_int_erf_jj_exchange	(mo_num,mo_num)
        double precision, allocatable	:: mo_two_e_int_erf_jj_anti	(mo_num,mo_num)


    mo_two_e_integrals_jj(i,j) = J_ij
    mo_two_e_integrals_jj_exchange(i,j) = K_ij
    mo_two_e_integrals_jj_anti(i,j) = J_ij - K_ij

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_integrals_erf_cache`
       * :c:data:`mo_integrals_erf_cache_min`
       * :c:data:`mo_integrals_erf_map`
       * :c:data:`mo_num`
       * :c:data:`mo_two_e_integrals_erf_in_map`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`core_energy_erf`

 
.. c:var:: double mo_two_e_int_erf_jj_anti_from_ao


    File : :file:`mo_two_e_ints/mo_bi_integrals_erf.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_two_e_int_erf_jj_from_ao	(mo_num,mo_num)
        double precision, allocatable	:: mo_two_e_int_erf_jj_exchange_from_ao	(mo_num,mo_num)
        double precision, allocatable	:: mo_two_e_int_erf_jj_anti_from_ao	(mo_num,mo_num)


    mo_two_e_integral_jj_from_ao(i,j) = J_ij
    mo_two_e_integrals_jj_exchange_from_ao(i,j) = J_ij
    mo_two_e_integrals_jj_anti_from_ao(i,j) = J_ij - K_ij

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_integrals_erf_map`
       * :c:data:`ao_integrals_threshold`
       * :c:data:`ao_num`
       * :c:data:`ao_two_e_integral_erf_schwartz`
       * :c:data:`ao_two_e_integrals_erf_in_map`
       * :c:data:`do_direct_integrals`
       * :c:data:`mo_coef`
       * :c:data:`mo_coef_transp`
       * :c:data:`mo_num`


 
.. c:var:: double mo_two_e_int_erf_jj_exchange


    File : :file:`mo_two_e_ints/mo_bi_integrals_erf.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_two_e_int_erf_jj	(mo_num,mo_num)
        double precision, allocatable	:: mo_two_e_int_erf_jj_exchange	(mo_num,mo_num)
        double precision, allocatable	:: mo_two_e_int_erf_jj_anti	(mo_num,mo_num)


    mo_two_e_integrals_jj(i,j) = J_ij
    mo_two_e_integrals_jj_exchange(i,j) = K_ij
    mo_two_e_integrals_jj_anti(i,j) = J_ij - K_ij

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_integrals_erf_cache`
       * :c:data:`mo_integrals_erf_cache_min`
       * :c:data:`mo_integrals_erf_map`
       * :c:data:`mo_num`
       * :c:data:`mo_two_e_integrals_erf_in_map`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`core_energy_erf`

 
.. c:var:: double mo_two_e_int_erf_jj_exchange_from_ao


    File : :file:`mo_two_e_ints/mo_bi_integrals_erf.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_two_e_int_erf_jj_from_ao	(mo_num,mo_num)
        double precision, allocatable	:: mo_two_e_int_erf_jj_exchange_from_ao	(mo_num,mo_num)
        double precision, allocatable	:: mo_two_e_int_erf_jj_anti_from_ao	(mo_num,mo_num)


    mo_two_e_integral_jj_from_ao(i,j) = J_ij
    mo_two_e_integrals_jj_exchange_from_ao(i,j) = J_ij
    mo_two_e_integrals_jj_anti_from_ao(i,j) = J_ij - K_ij

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_integrals_erf_map`
       * :c:data:`ao_integrals_threshold`
       * :c:data:`ao_num`
       * :c:data:`ao_two_e_integral_erf_schwartz`
       * :c:data:`ao_two_e_integrals_erf_in_map`
       * :c:data:`do_direct_integrals`
       * :c:data:`mo_coef`
       * :c:data:`mo_coef_transp`
       * :c:data:`mo_num`


 
.. c:var:: double mo_two_e_int_erf_jj_from_ao


    File : :file:`mo_two_e_ints/mo_bi_integrals_erf.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_two_e_int_erf_jj_from_ao	(mo_num,mo_num)
        double precision, allocatable	:: mo_two_e_int_erf_jj_exchange_from_ao	(mo_num,mo_num)
        double precision, allocatable	:: mo_two_e_int_erf_jj_anti_from_ao	(mo_num,mo_num)


    mo_two_e_integral_jj_from_ao(i,j) = J_ij
    mo_two_e_integrals_jj_exchange_from_ao(i,j) = J_ij
    mo_two_e_integrals_jj_anti_from_ao(i,j) = J_ij - K_ij

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_integrals_erf_map`
       * :c:data:`ao_integrals_threshold`
       * :c:data:`ao_num`
       * :c:data:`ao_two_e_integral_erf_schwartz`
       * :c:data:`ao_two_e_integrals_erf_in_map`
       * :c:data:`do_direct_integrals`
       * :c:data:`mo_coef`
       * :c:data:`mo_coef_transp`
       * :c:data:`mo_num`


 
.. c:var:: bool mo_two_e_integrals_erf_in_map


    File : :file:`mo_two_e_ints/mo_bi_integrals_erf.irp.f`

    .. code:: fortran

        logical	:: mo_two_e_integrals_erf_in_map	


    If True, the map of MO two-electron integrals is provided

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_two_e_integrals_erf_in_map`
       * :c:data:`ao_two_e_integrals_in_map`
       * :c:data:`ezfio_filename`
       * :c:data:`full_ijkl_bitmask_4`
       * :c:data:`human_quiet`
       * :c:data:`mo_class`
       * :c:data:`mo_coef`
       * :c:data:`mo_coef_transp`
       * :c:data:`mo_integrals_erf_map`
       * :c:data:`mo_integrals_threshold`
       * :c:data:`mo_num`
       * :c:data:`mpi_master`
       * :c:data:`n_int`
       * :c:data:`qp_max_mem`
       * :c:data:`read_mo_two_e_integrals_erf`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`core_fock_operator_erf`
       * :c:data:`int_erf_3_index`
       * :c:data:`mo_integrals_erf_cache`
       * :c:data:`mo_two_e_int_erf_jj`

 
.. c:var:: bool mo_two_e_integrals_in_map


    File : :file:`mo_two_e_ints/mo_bi_integrals.irp.f`

    .. code:: fortran

        logical	:: mo_two_e_integrals_in_map	


    If True, the map of MO two-electron integrals is provided

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_two_e_integrals_in_map`
       * :c:data:`gpu_num`
       * :c:data:`cholesky_mo_num`
       * :c:data:`cholesky_mo_transp`
       * :c:data:`cholesky_mo_transp`
       * :c:data:`do_ao_cholesky`
       * :c:data:`do_mo_cholesky`
       * :c:data:`ezfio_filename`
       * :c:data:`full_ijkl_bitmask_4`
       * :c:data:`gpu_num`
       * :c:data:`human_quiet`
       * :c:data:`mo_cholesky_double`
       * :c:data:`mo_class`
       * :c:data:`mo_coef`
       * :c:data:`mo_coef_transp`
       * :c:data:`mo_integrals_map`
       * :c:data:`mo_integrals_threshold`
       * :c:data:`mo_num`
       * :c:data:`mpi_master`
       * :c:data:`n_int`
       * :c:data:`qp_max_mem`
       * :c:data:`read_mo_two_e_integrals`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`all_mo_integrals`
       * :c:data:`core_fock_operator`
       * :c:data:`mo_integrals_cache`
       * :c:data:`mo_two_e_integrals_jj`

 
.. c:var:: double mo_two_e_integrals_jj


    File : :file:`mo_two_e_ints/mo_bi_integrals.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_two_e_integrals_jj	(mo_num,mo_num)
        double precision, allocatable	:: mo_two_e_integrals_jj_exchange	(mo_num,mo_num)
        double precision, allocatable	:: mo_two_e_integrals_jj_anti	(mo_num,mo_num)


    mo_two_e_integrals_jj(i,j) = J_ij
    mo_two_e_integrals_jj_exchange(i,j) = K_ij
    mo_two_e_integrals_jj_anti(i,j) = J_ij - K_ij

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`banned_excitation`
       * :c:data:`big_array_coulomb_integrals`
       * :c:data:`blas_handle`
       * :c:data:`cholesky_mo_num`
       * :c:data:`cholesky_mo_transp`
       * :c:data:`cholesky_mo_transp_sp`
       * :c:data:`do_mo_cholesky`
       * :c:data:`gpu_num`
       * :c:data:`mo_cholesky_double`
       * :c:data:`mo_integrals_cache`
       * :c:data:`mo_integrals_cache_min`
       * :c:data:`mo_integrals_cache_shift`
       * :c:data:`mo_integrals_map`
       * :c:data:`mo_num`
       * :c:data:`mo_two_e_integrals_in_map`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`all_mo_integrals`
       * :c:data:`core_energy`
       * :c:data:`ref_bitmask_energy_ab`
       * :c:data:`ref_bitmask_two_e_energy`

 
.. c:var:: double mo_two_e_integrals_jj_anti


    File : :file:`mo_two_e_ints/mo_bi_integrals.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_two_e_integrals_jj	(mo_num,mo_num)
        double precision, allocatable	:: mo_two_e_integrals_jj_exchange	(mo_num,mo_num)
        double precision, allocatable	:: mo_two_e_integrals_jj_anti	(mo_num,mo_num)


    mo_two_e_integrals_jj(i,j) = J_ij
    mo_two_e_integrals_jj_exchange(i,j) = K_ij
    mo_two_e_integrals_jj_anti(i,j) = J_ij - K_ij

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`banned_excitation`
       * :c:data:`big_array_coulomb_integrals`
       * :c:data:`blas_handle`
       * :c:data:`cholesky_mo_num`
       * :c:data:`cholesky_mo_transp`
       * :c:data:`cholesky_mo_transp_sp`
       * :c:data:`do_mo_cholesky`
       * :c:data:`gpu_num`
       * :c:data:`mo_cholesky_double`
       * :c:data:`mo_integrals_cache`
       * :c:data:`mo_integrals_cache_min`
       * :c:data:`mo_integrals_cache_shift`
       * :c:data:`mo_integrals_map`
       * :c:data:`mo_num`
       * :c:data:`mo_two_e_integrals_in_map`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`all_mo_integrals`
       * :c:data:`core_energy`
       * :c:data:`ref_bitmask_energy_ab`
       * :c:data:`ref_bitmask_two_e_energy`

 
.. c:var:: double mo_two_e_integrals_jj_exchange


    File : :file:`mo_two_e_ints/mo_bi_integrals.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_two_e_integrals_jj	(mo_num,mo_num)
        double precision, allocatable	:: mo_two_e_integrals_jj_exchange	(mo_num,mo_num)
        double precision, allocatable	:: mo_two_e_integrals_jj_anti	(mo_num,mo_num)


    mo_two_e_integrals_jj(i,j) = J_ij
    mo_two_e_integrals_jj_exchange(i,j) = K_ij
    mo_two_e_integrals_jj_anti(i,j) = J_ij - K_ij

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`banned_excitation`
       * :c:data:`big_array_coulomb_integrals`
       * :c:data:`blas_handle`
       * :c:data:`cholesky_mo_num`
       * :c:data:`cholesky_mo_transp`
       * :c:data:`cholesky_mo_transp_sp`
       * :c:data:`do_mo_cholesky`
       * :c:data:`gpu_num`
       * :c:data:`mo_cholesky_double`
       * :c:data:`mo_integrals_cache`
       * :c:data:`mo_integrals_cache_min`
       * :c:data:`mo_integrals_cache_shift`
       * :c:data:`mo_integrals_map`
       * :c:data:`mo_num`
       * :c:data:`mo_two_e_integrals_in_map`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`all_mo_integrals`
       * :c:data:`core_energy`
       * :c:data:`ref_bitmask_energy_ab`
       * :c:data:`ref_bitmask_two_e_energy`

 
.. c:var:: int n_pair_cache


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        integer	:: n_pair_cache	
        integer	:: n_pair_cache_padded	
        integer	:: pair_cache_nhash	
        integer	:: pair_cache_used	
        integer, allocatable	:: pair_cache_check	(2)


    n_pair_cache is the number of blocks the cap buys, computed from the cap
    arithmetically and before any array dimension is evaluated: IRPF90 emits
    allocate(...,stat=) and carries on after a failure, so an over-large cap
    has to be impossible rather than caught.
    
    This block must stay separate from the arrays below.  IRPF90 emits the
    allocations of a provider block before its body, so a dimension written
    here would be read while it is still 0.
    
    pair_cache_used counts the slots claimed so far, 0..n_pair_cache.  It is
    the freeze test: with 2*n_pair_cache_padded+1 buckets and at most
    n_pair_cache keys, at least n_pair_cache+1 buckets stay empty for the
    life of the process, so a probe always ends at one, and it is the slot
    pool, not the bucket table, that runs out.
    
    pair_cache_check(i) is 1 once class i has run its once-per-process
    comparison: i = 1 a block hit, i = 2 a column hit.  They are not gated on
    an environment variable: one branch on a zero flag per hit is free, and
    the comparison is the per-value guarantee at production shape.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`do_mo_cholesky`
       * :c:data:`mo_cholesky_double`
       * :c:data:`mo_num`
       * :c:data:`pair_cache_mb`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`pair_cache`
       * :c:data:`pair_cache_key`

 
.. c:var:: int n_pair_cache_padded


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        integer	:: n_pair_cache	
        integer	:: n_pair_cache_padded	
        integer	:: pair_cache_nhash	
        integer	:: pair_cache_used	
        integer, allocatable	:: pair_cache_check	(2)


    n_pair_cache is the number of blocks the cap buys, computed from the cap
    arithmetically and before any array dimension is evaluated: IRPF90 emits
    allocate(...,stat=) and carries on after a failure, so an over-large cap
    has to be impossible rather than caught.
    
    This block must stay separate from the arrays below.  IRPF90 emits the
    allocations of a provider block before its body, so a dimension written
    here would be read while it is still 0.
    
    pair_cache_used counts the slots claimed so far, 0..n_pair_cache.  It is
    the freeze test: with 2*n_pair_cache_padded+1 buckets and at most
    n_pair_cache keys, at least n_pair_cache+1 buckets stay empty for the
    life of the process, so a probe always ends at one, and it is the slot
    pool, not the bucket table, that runs out.
    
    pair_cache_check(i) is 1 once class i has run its once-per-process
    comparison: i = 1 a block hit, i = 2 a column hit.  They are not gated on
    an environment variable: one branch on a zero flag per hit is free, and
    the comparison is the per-value guarantee at production shape.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`do_mo_cholesky`
       * :c:data:`mo_cholesky_double`
       * :c:data:`mo_num`
       * :c:data:`pair_cache_mb`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`pair_cache`
       * :c:data:`pair_cache_key`

 
.. c:var:: double pair_cache


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        double precision, allocatable	:: pair_cache	(mo_num,mo_num,n_pair_cache_padded)


    pair_cache(i,j,slot) is <ij|kl> for the pair (k,l) whose key sits in the
    bucket that points at slot.  Column j of the block is column j of this
    array, so a column request is pair_cache(1:sze,j,slot).
    
    The allocate does not zero the array: its pages are touched only by the
    fills, so the RSS of a run follows the blocks it cached, not the cap.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`n_pair_cache`
       * :c:data:`pair_cache_mb`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`all_mo_integrals`

 
.. c:var:: int pair_cache_check


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        integer	:: n_pair_cache	
        integer	:: n_pair_cache_padded	
        integer	:: pair_cache_nhash	
        integer	:: pair_cache_used	
        integer, allocatable	:: pair_cache_check	(2)


    n_pair_cache is the number of blocks the cap buys, computed from the cap
    arithmetically and before any array dimension is evaluated: IRPF90 emits
    allocate(...,stat=) and carries on after a failure, so an over-large cap
    has to be impossible rather than caught.
    
    This block must stay separate from the arrays below.  IRPF90 emits the
    allocations of a provider block before its body, so a dimension written
    here would be read while it is still 0.
    
    pair_cache_used counts the slots claimed so far, 0..n_pair_cache.  It is
    the freeze test: with 2*n_pair_cache_padded+1 buckets and at most
    n_pair_cache keys, at least n_pair_cache+1 buckets stay empty for the
    life of the process, so a probe always ends at one, and it is the slot
    pool, not the bucket table, that runs out.
    
    pair_cache_check(i) is 1 once class i has run its once-per-process
    comparison: i = 1 a block hit, i = 2 a column hit.  They are not gated on
    an environment variable: one branch on a zero flag per hit is free, and
    the comparison is the per-value guarantee at production shape.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`do_mo_cholesky`
       * :c:data:`mo_cholesky_double`
       * :c:data:`mo_num`
       * :c:data:`pair_cache_mb`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`pair_cache`
       * :c:data:`pair_cache_key`

 
.. c:var:: int pair_cache_key


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        integer(size_t), allocatable	:: pair_cache_key	(pair_cache_nhash)
        integer, allocatable	:: pair_cache_slot	(pair_cache_nhash)


    Open addressing over pair_cache_nhash buckets, linear probing from
    mod(key,pair_cache_nhash)+1.  pair_cache_key(bucket) is 0 (empty), -1 (a
    thread is filling the block) or the key k + mo_num*(l-1) of the block in
    slot pair_cache_slot(bucket).  Only an empty bucket ends a probe; -1 is a
    key that is not there yet, and the thread that meets it computes uncached
    instead of waiting.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_pair_cache`


 
.. c:var:: int pair_cache_mb


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        integer	:: pair_cache_mb	


    Memory cap in MB for the pair-block cache.
    
    The cap is half of qp_max_mem, the target memory the rest of
    QP already sizes itself against (physical RAM minus 1 GB, or QP_MAXMEM
    when set).  Half is the share cholesky.irp.f gives its temporary AO
    buffer, and the two do not overlap in time; the cache's array is not
    zeroed by the allocate, so the cap is a ceiling on the fills and not a
    reservation of that many pages.
    
    The cap comes from qp_max_mem and not from the memory free at this
    instant, deliberately.  Once the pool is smaller than the demand, which
    pairs are admitted depends on the slot count; if the slot count depended
    on what else the machine was doing when the provider was built, two runs
    of the same input would differ in the last ulp of the PT2 row.  A stable
    budget is worth more than a precise one.  QP_MAXMEM is the way to shrink
    it on a shared machine.
    
    There is no per-run override.  The switch existed for the A/B that
    validated the cache, and it was removed once those arms were read: the cap
    is a deduction from the machine's budget, not a policy knob, and a knob
    only buys runs whose numbers cannot be compared with anything.  To measure
    a smaller arm, set QP_MAXMEM - which also shrinks every other QP buffer
    sized from it - or edit the line above in a scratch tree.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`do_mo_cholesky`
       * :c:data:`mo_cholesky_double`
       * :c:data:`mo_num`
       * :c:data:`qp_max_mem`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`all_mo_integrals`
       * :c:data:`n_pair_cache`
       * :c:data:`pair_cache`

 
.. c:var:: int pair_cache_nhash


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        integer	:: n_pair_cache	
        integer	:: n_pair_cache_padded	
        integer	:: pair_cache_nhash	
        integer	:: pair_cache_used	
        integer, allocatable	:: pair_cache_check	(2)


    n_pair_cache is the number of blocks the cap buys, computed from the cap
    arithmetically and before any array dimension is evaluated: IRPF90 emits
    allocate(...,stat=) and carries on after a failure, so an over-large cap
    has to be impossible rather than caught.
    
    This block must stay separate from the arrays below.  IRPF90 emits the
    allocations of a provider block before its body, so a dimension written
    here would be read while it is still 0.
    
    pair_cache_used counts the slots claimed so far, 0..n_pair_cache.  It is
    the freeze test: with 2*n_pair_cache_padded+1 buckets and at most
    n_pair_cache keys, at least n_pair_cache+1 buckets stay empty for the
    life of the process, so a probe always ends at one, and it is the slot
    pool, not the bucket table, that runs out.
    
    pair_cache_check(i) is 1 once class i has run its once-per-process
    comparison: i = 1 a block hit, i = 2 a column hit.  They are not gated on
    an environment variable: one branch on a zero flag per hit is free, and
    the comparison is the per-value guarantee at production shape.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`do_mo_cholesky`
       * :c:data:`mo_cholesky_double`
       * :c:data:`mo_num`
       * :c:data:`pair_cache_mb`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`pair_cache`
       * :c:data:`pair_cache_key`

 
.. c:var:: int pair_cache_slot


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        integer(size_t), allocatable	:: pair_cache_key	(pair_cache_nhash)
        integer, allocatable	:: pair_cache_slot	(pair_cache_nhash)


    Open addressing over pair_cache_nhash buckets, linear probing from
    mod(key,pair_cache_nhash)+1.  pair_cache_key(bucket) is 0 (empty), -1 (a
    thread is filling the block) or the key k + mo_num*(l-1) of the block in
    slot pair_cache_slot(bucket).  Only an empty bucket ends a probe; -1 is a
    key that is not there yet, and the thread that meets it computes uncached
    instead of waiting.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_pair_cache`


 
.. c:var:: int pair_cache_used


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        integer	:: n_pair_cache	
        integer	:: n_pair_cache_padded	
        integer	:: pair_cache_nhash	
        integer	:: pair_cache_used	
        integer, allocatable	:: pair_cache_check	(2)


    n_pair_cache is the number of blocks the cap buys, computed from the cap
    arithmetically and before any array dimension is evaluated: IRPF90 emits
    allocate(...,stat=) and carries on after a failure, so an over-large cap
    has to be impossible rather than caught.
    
    This block must stay separate from the arrays below.  IRPF90 emits the
    allocations of a provider block before its body, so a dimension written
    here would be read while it is still 0.
    
    pair_cache_used counts the slots claimed so far, 0..n_pair_cache.  It is
    the freeze test: with 2*n_pair_cache_padded+1 buckets and at most
    n_pair_cache keys, at least n_pair_cache+1 buckets stay empty for the
    life of the process, so a probe always ends at one, and it is the slot
    pool, not the bucket table, that runs out.
    
    pair_cache_check(i) is 1 once class i has run its once-per-process
    comparison: i = 1 a block hit, i = 2 a column hit.  They are not gated on
    an environment variable: one branch on a zero flag per hit is free, and
    the comparison is the per-value guarantee at production shape.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`do_mo_cholesky`
       * :c:data:`mo_cholesky_double`
       * :c:data:`mo_num`
       * :c:data:`pair_cache_mb`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`pair_cache`
       * :c:data:`pair_cache_key`

 
.. c:var:: bool use_banned_excitation


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        logical, allocatable	:: banned_excitation	(mo_num,mo_num)
        logical	:: use_banned_excitation	


    If true, the excitation is banned in the selection. Useful with local MOs.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`core_fock_operator`
       * :c:data:`mo_two_e_integrals_jj`

 
 
Subroutines / functions 
----------------------- 
 
.. c:function:: void add_integrals_to_map(void)


    File : :file:`mo_two_e_ints/mo_bi_integrals.irp.f`

    .. code:: fortran

        subroutine add_integrals_to_map(mask_ijkl)


    Adds integrals to the MO map according to some bitmask

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_two_e_integrals_in_map`
       * :c:data:`mo_coef`
       * :c:data:`mo_coef_transp`
       * :c:data:`mo_integrals_map`
       * :c:data:`mo_integrals_threshold`
       * :c:data:`mo_num`
       * :c:data:`n_int`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`mo_two_e_integrals_in_map`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bitstring_to_list`
       * :c:func:`get_ao_two_e_integrals`
       * :c:func:`insert_into_mo_integrals_map`
       * :c:func:`map_merge`
       * :c:func:`mo_two_e_integrals_index`
       * :c:func:`wall_time`

 
.. c:function:: void add_integrals_to_map_cholesky(void)


    File : :file:`mo_two_e_ints/mo_bi_integrals.irp.f`

    .. code:: fortran

        subroutine add_integrals_to_map_cholesky


    Adds integrals to the MO map using Cholesky vectors

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`gpu_num`
       * :c:data:`cholesky_mo_num`
       * :c:data:`cholesky_mo_transp`
       * :c:data:`cholesky_mo_transp`
       * :c:data:`gpu_num`
       * :c:data:`mo_cholesky_double`
       * :c:data:`mo_integrals_map`
       * :c:data:`mo_integrals_threshold`
       * :c:data:`mo_num`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`mo_two_e_integrals_in_map`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`add_integrals_to_map_cholesky_sp`
       * :c:func:`dgemm`
       * :c:func:`gpu_allocate`
       * :c:func:`gpu_deallocate`
       * :c:func:`gpu_dgemm`
       * :c:func:`gpu_download`
       * :c:func:`gpu_set_device`
       * :c:func:`map_append`
       * :c:func:`map_sort`
       * :c:func:`map_unique`
       * :c:func:`mo_two_e_integrals_index`

 
.. c:function:: void add_integrals_to_map_cholesky_sp(void)


    File : :file:`mo_two_e_ints/mo_bi_integrals.irp.f`

    .. code:: fortran

        subroutine add_integrals_to_map_cholesky_sp


    Adds integrals to the MO map using Cholesky vectors

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`gpu_num`
       * :c:data:`cholesky_mo_num`
       * :c:data:`cholesky_mo_transp_sp`
       * :c:data:`cholesky_mo_transp_sp_d`
       * :c:data:`gpu_num`
       * :c:data:`mo_integrals_map`
       * :c:data:`mo_integrals_threshold`
       * :c:data:`mo_num`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`add_integrals_to_map_cholesky`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`gpu_allocate`
       * :c:func:`gpu_deallocate`
       * :c:func:`gpu_download`
       * :c:func:`gpu_set_device`
       * :c:func:`gpu_sgemm`
       * :c:func:`map_append`
       * :c:func:`map_sort`
       * :c:func:`map_unique`
       * :c:func:`mo_two_e_integrals_index`
       * :c:func:`sgemm`

 
.. c:function:: void add_integrals_to_map_erf(void)


    File : :file:`mo_two_e_ints/mo_bi_integrals_erf.irp.f`

    .. code:: fortran

        subroutine add_integrals_to_map_erf(mask_ijkl)


    Adds integrals to tha MO map according to some bitmask

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_two_e_integrals_in_map`
       * :c:data:`human_quiet`
       * :c:data:`mo_coef`
       * :c:data:`mo_coef_transp`
       * :c:data:`mo_integrals_erf_map`
       * :c:data:`mo_integrals_threshold`
       * :c:data:`mo_num`
       * :c:data:`n_int`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`mo_two_e_integrals_erf_in_map`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bitstring_to_list`
       * :c:func:`bitstring_to_str`
       * :c:func:`cpu_time`
       * :c:func:`get_ao_two_e_integrals_erf`
       * :c:func:`insert_into_mo_integrals_erf_map`
       * :c:func:`map_merge`
       * :c:func:`mo_two_e_integrals_index`
       * :c:func:`wall_time`

 
.. c:function:: void clear_mo_erf_map(void)


    File : :file:`mo_two_e_ints/mo_bi_integrals_erf.irp.f`

    .. code:: fortran

        subroutine clear_mo_erf_map


    Frees the memory of the MO map

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_integrals_erf_map`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`map_deinit`

 
.. c:function:: void clear_mo_map(void)


    File : :file:`mo_two_e_ints/mo_bi_integrals.irp.f`

    .. code:: fortran

        subroutine clear_mo_map


    Frees the memory of the MO map

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_integrals_map`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`map_deinit`

 
.. c:function:: void dump_mo_integrals(void)


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        subroutine dump_mo_integrals(filename)


    Save to disk the |MO| integrals

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_integrals_map`
       * :c:data:`mpi_master`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`ezfio_set_work_empty`

 
.. c:function:: void four_idx_dgemm(void)


    File : :file:`mo_two_e_ints/mo_bi_integrals.irp.f`

    .. code:: fortran

        subroutine four_idx_dgemm


    Dense AO->MO transformation of the two-electron integrals by
    four successive DGEMM multiplications by mo_coef. Integrals with
    modulus at least mo_integrals_threshold are stored in
    mo_integrals_map with the mo_two_e_integrals_index key (i<=k,
    j<=l only). Called from the provider mo_two_e_integrals_in_map
    when do_ao_cholesky is False and ao_num**4*32.d-9 < qp_max_mem.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_two_e_integrals_in_map`
       * :c:data:`mo_coef`
       * :c:data:`mo_integrals_map`
       * :c:data:`mo_integrals_threshold`
       * :c:data:`mo_num`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`mo_two_e_integrals_in_map`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgemm`
       * :c:func:`get_ao_two_e_integrals`
       * :c:func:`map_append`
       * :c:func:`map_sort`
       * :c:func:`map_unique`
       * :c:func:`mo_two_e_integrals_index`

 
.. c:function:: void four_idx_dgemm_erf(void)


    File : :file:`mo_two_e_ints/mo_bi_integrals_erf.irp.f`

    .. code:: fortran

        subroutine four_idx_dgemm_erf


    Dense AO->MO transformation of the ERF two-electron integrals by
    four successive DGEMM multiplications by mo_coef. Integrals with
    modulus at least mo_integrals_threshold are stored in
    mo_integrals_erf_map with the mo_two_e_integrals_index key
    (i<=k, j<=l only). Called from the provider
    mo_two_e_integrals_erf_in_map when ao_num**4*32.d-9 < qp_max_mem.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`mo_coef`
       * :c:data:`mo_integrals_erf_map`
       * :c:data:`mo_integrals_threshold`
       * :c:data:`mo_num`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`mo_two_e_integrals_erf_in_map`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgemm`
       * :c:func:`get_ao_two_e_integrals_erf`
       * :c:func:`map_append`
       * :c:func:`map_sort`
       * :c:func:`map_unique`
       * :c:func:`mo_two_e_integrals_index`

 
.. c:function:: void get_mo_erf_map_size(void)


    File : :file:`mo_two_e_ints/map_integrals_erf.irp.f`

    .. code:: fortran

        integer*8 function get_mo_erf_map_size()


    Returns the number of elements in the |MO| map

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_integrals_erf_map`

 
.. c:function:: void get_mo_map_size(void)


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        integer*8 function get_mo_map_size()


    Return the number of elements in the MO map

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_integrals_map`

 
.. c:function:: void get_mo_two_e_integral_erf(void)


    File : :file:`mo_two_e_ints/map_integrals_erf.irp.f`

    .. code:: fortran

        double precision function get_mo_two_e_integral_erf(i,j,k,l,map)


    Returns one integral $\langle ij|kl \rangle$ in the |MO| basis

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_integrals_erf_cache`
       * :c:data:`mo_integrals_erf_cache_min`
       * :c:data:`mo_two_e_integrals_erf_in_map`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`map_get`
       * :c:func:`two_e_integrals_index`

 
.. c:function:: void get_mo_two_e_integrals(void)


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        subroutine get_mo_two_e_integrals(j,k,l,sze,out_val,map)


    Returns multiple integrals <ij|kl> in the MO basis, all
    i for j,k,l fixed.
    
    Served from the pair-block cache when the block (k,l) is cached: this is
    then column j of that block.  Otherwise, and always when the cache is
    disabled, the call is get_mo_two_e_integrals_uncached, unchanged.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`banned_excitation`
       * :c:data:`mo_num`
       * :c:data:`n_pair_cache`
       * :c:data:`pair_cache`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`get_mo_two_e_integrals_i1j1`
       * :c:func:`get_mo_two_e_integrals_ij_uncached`
       * :c:func:`i_h_j_double_alpha_beta_s2_sorted`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_mo_two_e_integrals_uncached`
       * :c:func:`pair_cache_probe`
       * :c:func:`pair_cache_verify_column`

 
.. c:function:: void get_mo_two_e_integrals_cache(void)


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        subroutine get_mo_two_e_integrals_cache(j,k,l,sze,out_val)


    Returns multiple integrals <ij|kl> in the MO basis, all
    i for j,k,l fixed, all integrals from the cache

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_integrals_cache`
       * :c:data:`mo_integrals_cache_min`
       * :c:data:`mo_integrals_cache_shift`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`get_mo_two_e_integrals_i1j1`
       * :c:func:`get_mo_two_e_integrals_ij_uncached`
       * :c:func:`get_mo_two_e_integrals_uncached`

 
.. c:function:: void get_mo_two_e_integrals_erf(void)


    File : :file:`mo_two_e_ints/map_integrals_erf.irp.f`

    .. code:: fortran

        subroutine get_mo_two_e_integrals_erf(j,k,l,sze,out_val,map)


    Returns multiple integrals $\langle ij|kl \rangle$ in the |MO| basis, all
    i for j,k,l fixed.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_two_e_integrals_erf_in_map`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`map_get_many`
       * :c:func:`two_e_integrals_index`

 
.. c:function:: void get_mo_two_e_integrals_erf_coulomb_ii(void)


    File : :file:`mo_two_e_ints/map_integrals_erf.irp.f`

    .. code:: fortran

        subroutine get_mo_two_e_integrals_erf_coulomb_ii(k,l,sze,out_val,map)


    Returns multiple integrals $\langle ki|li \rangle$
    
    k(1)i(2) 1/r12 l(1)i(2) :: out_val(i1)
    for k,l fixed.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_two_e_integrals_erf_in_map`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`map_get_many`
       * :c:func:`two_e_integrals_index`

 
.. c:function:: void get_mo_two_e_integrals_erf_exch_ii(void)


    File : :file:`mo_two_e_ints/map_integrals_erf.irp.f`

    .. code:: fortran

        subroutine get_mo_two_e_integrals_erf_exch_ii(k,l,sze,out_val,map)


    Returns multiple integrals $\langle ki|il \rangle$
    
    $\int k(1)i(2) \frac{1}{r_{12}} i(1)l(2)$ :: out_val(i1)
    for k,l fixed.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_two_e_integrals_erf_in_map`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`map_get_many`
       * :c:func:`two_e_integrals_index`

 
.. c:function:: void get_mo_two_e_integrals_erf_i1j1(void)


    File : :file:`mo_two_e_ints/map_integrals_erf.irp.f`

    .. code:: fortran

        subroutine get_mo_two_e_integrals_erf_i1j1(k,l,sze,out_array,map)


    Returns multiple integrals $\langle ik|jl \rangle$ in the |MO| basis, all
    $\int i(1)j(1) \frac{\erf(\mu * r_{12})}{r_{12}} k(2)l(2)$
    i, j for k,l fixed.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_integrals_erf_map`
       * :c:data:`mo_two_e_integrals_erf_in_map`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`i2sort`
       * :c:func:`i8sort`
       * :c:func:`isort`
       * :c:func:`map_get_many`
       * :c:func:`two_e_integrals_index`

 
.. c:function:: void get_mo_two_e_integrals_erf_ij(void)


    File : :file:`mo_two_e_ints/map_integrals_erf.irp.f`

    .. code:: fortran

        subroutine get_mo_two_e_integrals_erf_ij(k,l,sze,out_array,map)


    Returns multiple integrals $\langle ij|kl \rangle$ in the |MO| basis, all
    $\int i(1)j(2) \frac{1}{r_{12}} k(1)l(2)$
    i, j for k,l fixed.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_integrals_erf_map`
       * :c:data:`mo_two_e_integrals_erf_in_map`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`i2sort`
       * :c:func:`i8sort`
       * :c:func:`isort`
       * :c:func:`map_get_many`
       * :c:func:`two_e_integrals_index`

 
.. c:function:: void get_mo_two_e_integrals_i1j1(void)


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        subroutine get_mo_two_e_integrals_i1j1(k,l,sze,out_array,map)


    Returns multiple integrals <ik|jl> in the MO basis, all
    i(1)j(1) 1/r12 k(2)l(2)
    i, j for k,l fixed.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`cholesky_mo_num`
       * :c:data:`cholesky_mo_transp`
       * :c:data:`do_mo_cholesky`
       * :c:data:`gpu_busy`
       * :c:data:`gpu_integral_buffer1`
       * :c:data:`gpu_num`
       * :c:data:`mo_integrals_cache_min`
       * :c:data:`mo_num`
       * :c:data:`mo_two_e_integrals_in_map`
       * :c:data:`nproc_max`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`i_h_j_double_alpha_beta_s2`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgemv`
       * :c:func:`get_mo_two_e_integrals`
       * :c:func:`get_mo_two_e_integrals_cache`
       * :c:func:`gpu_dgemv`
       * :c:func:`gpu_download`
       * :c:func:`gpu_set_busy`
       * :c:func:`gpu_set_device`
       * :c:func:`gpu_unset_busy`
       * :c:func:`qp_bug`

 
.. c:function:: void get_mo_two_e_integrals_ij(void)


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        subroutine get_mo_two_e_integrals_ij(k,l,sze,out_array,map)


    Returns multiple integrals <ij|kl> in the MO basis, all
    i(1)j(2) 1/r12 k(1)l(2)
    i, j for k,l fixed.
    
    Served from the pair-block cache when the block (k,l) is cached.
    Otherwise, and always when the cache is disabled, the call is
    get_mo_two_e_integrals_ij_uncached, unchanged.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`n_pair_cache`
       * :c:data:`pair_cache`
       * :c:data:`pair_cache_key`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_nstates_openmp_work_1_cholesky`
       * :c:func:`h_s2_u_0_nstates_openmp_work_2_cholesky`
       * :c:func:`h_s2_u_0_nstates_openmp_work_3_cholesky`
       * :c:func:`h_s2_u_0_nstates_openmp_work_4_cholesky`
       * :c:func:`h_s2_u_0_nstates_openmp_work_n_int_cholesky`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_mo_two_e_integrals_ij_uncached`
       * :c:func:`pair_cache_claim`
       * :c:func:`pair_cache_probe`
       * :c:func:`pair_cache_verify_block`

 
.. c:function:: void get_mo_two_e_integrals_ij_uncached(void)


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        subroutine get_mo_two_e_integrals_ij_uncached(k,l,sze,out_array,map)


    Returns multiple integrals <ij|kl> in the MO basis, all
    i(1)j(2) 1/r12 k(1)l(2)
    i, j for k,l fixed.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`cholesky_mo_num`
       * :c:data:`cholesky_mo_transp`
       * :c:data:`cholesky_mo_transp_sp`
       * :c:data:`cholesky_mo_transp_sp_d`
       * :c:data:`do_mo_cholesky`
       * :c:data:`gpu_busy`
       * :c:data:`gpu_integral_buffer1`
       * :c:data:`gpu_num`
       * :c:data:`mo_cholesky_double`
       * :c:data:`mo_integrals_cache_min`
       * :c:data:`mo_num`
       * :c:data:`nproc_max`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`get_mo_two_e_integrals_ij`
       * :c:func:`pair_cache_verify_block`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`davidson_apply_stats_fill`
       * :c:func:`dgemm`
       * :c:func:`get_mo_two_e_integrals`
       * :c:func:`get_mo_two_e_integrals_cache`
       * :c:func:`gpu_dgemm`
       * :c:func:`gpu_download`
       * :c:func:`gpu_set_busy`
       * :c:func:`gpu_set_device`
       * :c:func:`gpu_sgemm`
       * :c:func:`gpu_unset_busy`
       * :c:func:`pair_block_stats_add`
       * :c:func:`qp_bug`
       * :c:func:`sgemm`
       * :c:func:`wall_time`

 
.. c:function:: void get_mo_two_e_integrals_uncached(void)


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        subroutine get_mo_two_e_integrals_uncached(j,k,l,sze,out_val,map)


    Returns multiple integrals <ij|kl> in the MO basis, all
    i for j,k,l fixed.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`banned_excitation`
       * :c:data:`cholesky_mo_num`
       * :c:data:`cholesky_mo_transp`
       * :c:data:`cholesky_mo_transp_sp`
       * :c:data:`cholesky_mo_transp_sp_d`
       * :c:data:`do_mo_cholesky`
       * :c:data:`gpu_busy`
       * :c:data:`gpu_integral_buffer1`
       * :c:data:`gpu_num`
       * :c:data:`mo_cholesky_double`
       * :c:data:`mo_integrals_cache`
       * :c:data:`mo_integrals_cache_min`
       * :c:data:`mo_num`
       * :c:data:`mo_two_e_integrals_in_map`
       * :c:data:`nproc_max`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`get_mo_two_e_integrals`
       * :c:func:`pair_cache_verify_column`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgemv`
       * :c:func:`get_mo_two_e_integrals_cache`
       * :c:func:`gpu_dgemv`
       * :c:func:`gpu_download`
       * :c:func:`gpu_set_busy`
       * :c:func:`gpu_set_device`
       * :c:func:`gpu_sgemv`
       * :c:func:`gpu_unset_busy`
       * :c:func:`map_get`
       * :c:func:`pair_block_stats_add_col`
       * :c:func:`qp_bug`
       * :c:func:`sgemv`
       * :c:func:`wall_time`

 
.. c:function:: void get_two_e_integral(void)


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        double precision function get_two_e_integral(i,j,k,l,map)


    Returns one integral <ij|kl> in the MO basis

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`banned_excitation`
       * :c:data:`big_array_coulomb_integrals`
       * :c:data:`cholesky_mo_num`
       * :c:data:`cholesky_mo_transp`
       * :c:data:`cholesky_mo_transp_sp`
       * :c:data:`do_mo_cholesky`
       * :c:data:`mo_cholesky_double`
       * :c:data:`mo_integrals_cache`
       * :c:data:`mo_integrals_cache_min`
       * :c:data:`mo_integrals_cache_shift`
       * :c:data:`mo_two_e_integrals_in_map`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`map_get`
       * :c:func:`two_e_integrals_index`

 
.. c:function:: void get_two_e_integral_cache(void)


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        double precision function get_two_e_integral_cache(i,j,k,l,cache,m,s)


    Returns one integral <ij|kl> in the MO basis taken from the cache

 
.. c:function:: void insert_into_mo_integrals_erf_map(void)


    File : :file:`mo_two_e_ints/map_integrals_erf.irp.f`

    .. code:: fortran

        subroutine insert_into_mo_integrals_erf_map(n_integrals,                 &
              buffer_i, buffer_values, thr)


    Create new entry into |MO| map, or accumulate in an existing entry

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_integrals_erf_map`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`add_integrals_to_map_erf`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`map_update`

 
.. c:function:: void insert_into_mo_integrals_map(void)


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        subroutine insert_into_mo_integrals_map(n_integrals,                 &
              buffer_i, buffer_values, thr)


    Create new entry into MO map, or accumulate in an existing entry

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_integrals_map`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`add_integrals_to_map`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`map_update`

 
.. c:function:: void load_mo_integrals(void)


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        integer function load_mo_integrals(filename)


    Read from disk the |MO| integrals

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_integrals_map`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`cache_map_reallocate`
       * :c:func:`lock_io`
       * :c:func:`map_deinit`
       * :c:func:`map_sort`
       * :c:func:`unlock_io`

 
.. c:function:: void load_mo_integrals_erf(void)


    File : :file:`mo_two_e_ints/map_integrals_erf.irp.f`

    .. code:: fortran

        integer function load_mo_integrals_erf(filename)


    Read from disk the |MO| erf integrals

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_integrals_erf_map`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`cache_map_reallocate`
       * :c:func:`map_deinit`
       * :c:func:`map_sort`

 
.. c:function:: void mo_two_e_integral(void)


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        double precision function mo_two_e_integral(i,j,k,l)


    Returns one integral <ij|kl> in the MO basis

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`all_mo_integrals`
       * :c:data:`mo_integrals_map`

 
.. c:function:: void mo_two_e_integral_erf(void)


    File : :file:`mo_two_e_ints/map_integrals_erf.irp.f`

    .. code:: fortran

        double precision function mo_two_e_integral_erf(i,j,k,l)


    Returns one integral $\langle ij|kl \rangle$ in the |MO| basis

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_integrals_erf_cache`
       * :c:data:`mo_integrals_erf_map`
       * :c:data:`mo_two_e_integrals_erf_in_map`

 
.. c:function:: void mo_two_e_integrals_erf_index(void)


    File : :file:`mo_two_e_ints/mo_bi_integrals_erf.irp.f`

    .. code:: fortran

        subroutine mo_two_e_integrals_erf_index(i,j,k,l,i1)


    Computes an unique index for i,j,k,l integrals

 
.. c:function:: void mo_two_e_integrals_index(void)


    File : :file:`mo_two_e_ints/mo_bi_integrals.irp.f`

    .. code:: fortran

        subroutine mo_two_e_integrals_index(i,j,k,l,i1)


    Computes an unique index for i,j,k,l integrals

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`add_integrals_to_map`
       * :c:func:`add_integrals_to_map_cholesky`
       * :c:func:`add_integrals_to_map_cholesky_sp`
       * :c:func:`add_integrals_to_map_erf`
       * :c:func:`four_idx_dgemm`
       * :c:func:`four_idx_dgemm_erf`

 
.. c:function:: void pair_cache_claim(void)


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        subroutine pair_cache_claim(k,l,slot,bucket)


    Must be called under CRITICAL(pair_cache_probe).  Re-walks the chain,
    because the state may have changed since the lock-free probe, and claims
    the first empty bucket if the slot pool still has room.
    
    slot =  0: the pool is exhausted and the table is frozen; the caller
                computes uncached and stores nothing.
    slot = -1: the block is there, or another thread is filling it; either way
                the caller computes its own copy and stores nothing.
    slot >  0: the caller owns the fill of this slot, and bucket is where the
                key must be published once the block is written.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`n_pair_cache`
       * :c:data:`pair_cache_key`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`get_mo_two_e_integrals_ij`

 
.. c:function:: void pair_cache_probe(void)


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        subroutine pair_cache_probe(k,l,slot)


    slot = the cache slot holding the block (k,l), or 0 if it is not ready.
    Never waits: a block being filled by another thread reports 0.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`n_pair_cache`
       * :c:data:`pair_cache_key`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`get_mo_two_e_integrals`
       * :c:func:`get_mo_two_e_integrals_ij`

 
.. c:function:: void pair_cache_verify_block(void)


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        subroutine pair_cache_verify_block(k,l,sze,cached)


    Once per process: is the block the walk is about to use bit-identical to
    what the uncached routine returns?  dgemm against dgemm, so the tolerance
    is zero - this is the check that sees a transposed, shifted or
    mis-strided block, and it runs at the production shape on the production
    BLAS.  The reference goes to a local dummy map: naming mo_integrals_map
    would ask IRPF90 to build the sparse MO map, which Cholesky mode never
    builds.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_pair_cache`
       * :c:data:`pair_cache`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`get_mo_two_e_integrals_ij`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_mo_two_e_integrals_ij_uncached`
       * :c:func:`qp_bug`

 
.. c:function:: void pair_cache_verify_column(void)


    File : :file:`mo_two_e_ints/map_integrals.irp.f`

    .. code:: fortran

        subroutine pair_cache_verify_column(j,k,l,sze,cached)


    Once per process: does the column the walk reads from a cached block
    carry the right values?  Not the same bits, and it cannot be: the block
    was produced by a dgemm, today's column by a dgemv, and the two differ at
    ~1e-11 relative on this BLAS (see PAIR_BLOCK_CACHE.md).  The test is on
    the 2-norm of the difference against the 2-norm of the column, so a
    near-zero element with a large relative error cannot fail it while a
    transposed or shifted column - which scores O(1) - cannot pass it.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_pair_cache`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`get_mo_two_e_integrals`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_mo_two_e_integrals_uncached`
       * :c:func:`qp_bug`

 
.. c:function:: void provide_all_mo_integrals_erf(void)


    File : :file:`mo_two_e_ints/mo_bi_integrals_erf.irp.f`

    .. code:: fortran

        subroutine provide_all_mo_integrals_erf


    Provides all the main ERF MO two-electron integral quantities in
    one call: the map mo_integrals_erf_map, the 2-index arrays
    mo_two_e_int_erf_jj (=J_ij), mo_two_e_int_erf_jj_exchange
    (=K_ij), mo_two_e_int_erf_jj_anti (=J_ij-K_ij), and the logical
    mo_two_e_integrals_erf_in_map.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_integrals_erf_map`
       * :c:data:`mo_two_e_int_erf_jj`
       * :c:data:`mo_two_e_int_erf_jj`
       * :c:data:`mo_two_e_int_erf_jj`
       * :c:data:`mo_two_e_integrals_erf_in_map`

 
.. c:function:: void save_erf_two_e_integrals_mo(void)


    File : :file:`mo_two_e_ints/routines_save_integrals_erf.irp.f`

    .. code:: fortran

        subroutine save_erf_two_e_integrals_mo


    Saves the map of the MO range-separated (erf) two-electron
    integrals to the EZFIO file, in the work directory
    (work/mo_ints_erf), marks the work directory as not empty, and
    sets io_mo_two_e_integrals_erf to 'Read', so that the
    integrals are read back from the file at the next run.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ezfio_filename`
       * :c:data:`mo_integrals_erf_map`
       * :c:data:`mo_two_e_integrals_erf_in_map`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`ezfio_set_mo_two_e_ints_io_mo_two_e_integrals_erf`
       * :c:func:`ezfio_set_work_empty`
       * :c:func:`map_save_to_disk`

 
.. c:function:: void save_erf_two_e_ints_mo_into_ints_mo(void)


    File : :file:`mo_two_e_ints/routines_save_integrals_erf.irp.f`

    .. code:: fortran

        subroutine save_erf_two_e_ints_mo_into_ints_mo


    Saves the map of the MO range-separated (erf) two-electron
    integrals to the EZFIO file, but in the file of the regular MO
    integrals (work/mo_ints), marks the work directory as not empty,
    and sets io_mo_two_e_integrals to 'Read', so that at the next run
    the erf integrals are read as the regular two-electron integrals.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ezfio_filename`
       * :c:data:`mo_integrals_erf_map`
       * :c:data:`mo_two_e_integrals_erf_in_map`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`ezfio_set_mo_two_e_ints_io_mo_two_e_integrals`
       * :c:func:`ezfio_set_work_empty`
       * :c:func:`map_save_to_disk`

