.. _module_generators_full_tc:

.. program:: generators_full_tc

.. default-role:: option

==================
generators_full_tc
==================

Generators for the transcorrelated wave function, as all the
determinants of the variational space.

As in :ref:`module_generators_full`, the generators are the
determinants of the wave function truncated to the largest norm
contributions, with
:option:`determinants threshold_generators`. The difference is that
the norm contributions are those of the transcorrelated wave
function, so that the truncation applies to the transcorrelated
expansion.

This module is intended to be included in the :file:`NEED` file to
define a full set of generators for transcorrelated calculations.



Providers
---------

.. c:var:: int degree_max_generators


    File : :file:`generators_full_tc/generators.irp.f`

    .. code:: fortran

        integer	:: degree_max_generators


    Max degree of excitation (respect to HF) of the generators

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`hf_bitmask`
       * :c:data:`n_det_generators`
       * :c:data:`n_int`
       * :c:data:`psi_det_generators`



.. c:var:: int n_det_generators


    File : :file:`generators_full_tc/generators.irp.f`

    .. code:: fortran

        integer(size_t)	:: n_det_generators


    For Single reference wave functions, the number of generators is 1 : the
    Hartree-Fock determinant

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`human_t0`
       * :c:data:`mpi_master`
       * :c:data:`n_det`
       * :c:data:`output_wall_time_0`
       * :c:data:`psi_det_sorted_tc`
       * :c:data:`threshold_generators`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`degree_max_generators`
       * :c:data:`pt2_f`
       * :c:data:`pt2_j`
       * :c:data:`pt2_n_tasks`
       * :c:data:`pt2_n_teeth`
       * :c:data:`pt2_u`
       * :c:data:`pt2_w`


.. c:var:: double psi_coef_generators


    File : :file:`generators_full_tc/generators.irp.f`

    .. code:: fortran

        integer(bit_kind), allocatable	:: psi_det_generators	(N_int,2,psi_det_size)
        double precision, allocatable	:: psi_coef_generators	(psi_det_size,N_states)


    For Single reference wave functions, the generator is the
    Hartree-Fock determinant

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`psi_det_size`
       * :c:data:`psi_det_sorted_tc`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`degree_max_generators`


.. c:var:: double psi_coef_sorted_gen


    File : :file:`generators_full_tc/generators.irp.f`

    .. code:: fortran

        integer(bit_kind), allocatable	:: psi_det_sorted_gen	(N_int,2,psi_det_size)
        double precision, allocatable	:: psi_coef_sorted_gen	(psi_det_size,N_states)
        integer(size_t), allocatable	:: psi_det_sorted_gen_order	(psi_det_size)


    For Single reference wave functions, the generator is the
    Hartree-Fock determinant

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`psi_det_size`
       * :c:data:`psi_det_sorted_tc`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`psi_selectors`
       * :c:data:`pt2_n_teeth`
       * :c:data:`pt2_w`


.. c:var:: int psi_det_generators


    File : :file:`generators_full_tc/generators.irp.f`

    .. code:: fortran

        integer(bit_kind), allocatable	:: psi_det_generators	(N_int,2,psi_det_size)
        double precision, allocatable	:: psi_coef_generators	(psi_det_size,N_states)


    For Single reference wave functions, the generator is the
    Hartree-Fock determinant

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`psi_det_size`
       * :c:data:`psi_det_sorted_tc`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`degree_max_generators`


.. c:var:: int psi_det_sorted_gen


    File : :file:`generators_full_tc/generators.irp.f`

    .. code:: fortran

        integer(bit_kind), allocatable	:: psi_det_sorted_gen	(N_int,2,psi_det_size)
        double precision, allocatable	:: psi_coef_sorted_gen	(psi_det_size,N_states)
        integer(size_t), allocatable	:: psi_det_sorted_gen_order	(psi_det_size)


    For Single reference wave functions, the generator is the
    Hartree-Fock determinant

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`psi_det_size`
       * :c:data:`psi_det_sorted_tc`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`psi_selectors`
       * :c:data:`pt2_n_teeth`
       * :c:data:`pt2_w`


.. c:var:: int psi_det_sorted_gen_order


    File : :file:`generators_full_tc/generators.irp.f`

    .. code:: fortran

        integer(bit_kind), allocatable	:: psi_det_sorted_gen	(N_int,2,psi_det_size)
        double precision, allocatable	:: psi_coef_sorted_gen	(psi_det_size,N_states)
        integer(size_t), allocatable	:: psi_det_sorted_gen_order	(psi_det_size)


    For Single reference wave functions, the generator is the
    Hartree-Fock determinant

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`psi_det_size`
       * :c:data:`psi_det_sorted_tc`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`psi_selectors`
       * :c:data:`pt2_n_teeth`
       * :c:data:`pt2_w`


.. c:var:: double select_max


    File : :file:`generators_full_tc/generators.irp.f`

    .. code:: fortran

        double precision, allocatable	:: select_max	(size_select_max)


    Memo to skip useless selectors

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`size_select_max`



.. c:var:: int size_select_max


    File : :file:`generators_full_tc/generators.irp.f`

    .. code:: fortran

        integer	:: size_select_max


    Size of the select_max array

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`select_max`
