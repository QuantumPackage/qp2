.. _module_generators_cas: 
 
.. program:: generators_cas 
 
.. default-role:: option 
 
==============
generators_cas
==============

Generators for the perturbation energy, as the determinants of a
|CAS|.

The generators are the determinants of the wave function that belong
to the |CAS|: the |MOs| of the |CAS| are the ones set as active with
the :ref:`qp_set_mo_class` command. The subroutine
:c:func:`extract_cas` replaces the total wave function by its
normalized projection on the |CAS|.

This module is intended to be included in the :file:`NEED` file to
define the generators as the |CAS| determinants, which is useful to
define post-CAS approaches (see the cassd module for instance).
 
 
 
Subroutines / functions 
----------------------- 
 
.. c:function:: void extract_cas(void)


    File : :file:`generators_cas/extract_cas.irp.f`

    .. code:: fortran

        subroutine extract_cas


    Replaces the total wave function by the normalized projection on the CAS.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_det_generators`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`psi_coef`
       * :c:data:`psi_det`
       * :c:data:`psi_det_generators`

    Touches:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`psi_coef`
       * :c:data:`psi_det`

