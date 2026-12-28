.. _qp_update:

=========
qp_update
=========

.. program:: qp_update

This command updates the |QP| checkout from the current branch's configured
upstream. It does not assume a ``master`` branch or a particular remote name.

Usage
-----

.. code:: bash

    qp_update [-h]

.. option:: -h, --help

    Print the help message and exit.

After asking for confirmation, the command runs the following steps in
:file:`$QP_ROOT`:

.. code:: bash

    git pull --ff-only
    git submodule sync --recursive
    git submodule update --init --recursive
    make clean       # or: ninja clean
    make             # or: ninja

The pull uses the current branch's upstream and permits fast-forwards only.
The recursive submodule synchronization and update happen before the selected
Make or Ninja build. Every step is checked: a failed pull, submodule update,
clean, or build stops the command with a nonzero status, including when it is
invoked as ``qp update``. Local changes that conflict with the upstream version
therefore prevent the rebuild instead of being hidden by a later successful
command. As with any update, the |EZFIO| files created by a previous version
should be checked with :ref:`qp_edit` with ``--check``, or simply re-created.
