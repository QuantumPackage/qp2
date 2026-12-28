#!/usr/bin/env python3


import os
import sys
import configparser

from module_handler import get_binaries


def plugin_inventory(qp_root):
  """Return plugin-owned module and program page basenames.

  Installed plugins are symlinks under src/, which the core generator skips.
  Inspect the plugin sources directly so their tracked pages are not mistaken
  for orphaned core pages during pruning.
  """
  modules = set()
  programs = set()
  plugin_root = os.path.join(qp_root, 'plugins')
  if not os.path.isdir(plugin_root):
    return modules, programs
  for root, dirs, files in os.walk(plugin_root):
    dirs[:] = sorted(d for d in dirs
                     if d not in ('IRPF90_temp', 'IRPF90_man'))
    if 'NEED' in files:
      modules.add(os.path.basename(root).lower())
    if any(name.endswith('.irp.f') for name in files):
      programs.update(os.path.basename(binary)
                      for binary, _program in get_binaries(root))
  return modules, programs


def write_rst(path, lines):
  """Write RST without generator-introduced trailing whitespace."""
  text = "\n".join(lines)
  cleaned = "\n".join(line.rstrip() for line in text.splitlines())
  if text.endswith("\n") and not cleaned.endswith("\n"):
    cleaned += "\n"
  with open(path, 'w') as f:
    f.write(cleaned)


def generate_modules(abs_module, entities, local_entities=None):
  """Generates the doc for modules. local_entities is the entity dict read
     from the module's own IRPF90_man (built modules); when it is None the
     module is provider-only and its entities are looked up in the global
     `entities` dict under its module name."""
  MODULE = os.path.split(abs_module)[-1]
  module = MODULE.lower()
  if module == "dummy":
    return set()

  generated_programs = set()
  readme_file = os.path.join(abs_module, 'README.rst')
  if os.path.exists(readme_file):
    with open(readme_file, 'r') as f:
      readme = f.read()
  else:
    readme = ("%s\n%s\n\nNo README.rst in this module; the providers and\n"
              "subroutines below are documented from the irpf90 man "
              "pages." % (module, "="*len(module)))
  rst = [
    ".. _module_%s:"%(module), "", 
    ".. program:: %s"%(module), "", 
    ".. default-role:: option", "", 
    readme, "", 
  ]

  EZFIO = os.path.join(abs_module,'EZFIO.cfg')
  if os.path.exists(EZFIO):
    rst += ["", "EZFIO parameters", "----------------", ""]
    config_file = configparser.ConfigParser()
    with open(EZFIO, 'r') as f:
#        config_file.readfp(f)
        config_file.read_file(f)
        for section in config_file.sections():
            doc = config_file.get(section, "doc")
            doc = "    " + doc.replace("\n", "\n\n    ")+"\n"
            try:
                default = config_file.get(section, "default")
                default = "    " + "Default: %s\n"%default
            except:
                default = ""
            rst += [".. option:: %s\n"%(section), doc, default]

  src = local_entities if local_entities is not None \
      else {k: e for k, e in entities.items()
            if e.get("module", "").lower() == module.lower()}
  providers = []
  subroutines = {}
  for k in sorted(src.keys()):
    e = src[k]
    if e.get("module", "").lower() == module.lower():
        if "/" not in e["file"] and e["file"] != "ezfio_interface.irp.f":
            if e["type"] == 's':
                subroutines[e["name"]] = e
            elif e["type"] == 'p':
                providers.append(e)

  # Sort explicitly: directory iteration order differs between filesystems,
  # and the Programs list must not depend on the machine that ran the generator.
  progs = sorted(get_binaries(abs_module),
                 key=lambda p: os.path.basename(p[0]))
  binaries = [os.path.basename(p[0]) for p in progs]
  prog_names = set(p[1].lower() for p in progs)

  if progs:
    rst += ["", "Programs", "--------", ""]
    for binary, prog in progs:
        try:
            subroutines[prog.lower()]
        except KeyError:
            print("Error: The program %s (binary %s) in %s has no man page; \
you probably did not run ninja at the root."%
                (prog, os.path.basename(binary), abs_module))
            sys.exit(1)
        # The program page is anchored by the binary (file) name, which is
        # unique. The program statement name need not be: two tools
        # programs both declare 'program print_hamiltonian'.
        rst += [" * :ref:`%s`"%(os.path.basename(binary))]

  if providers:
    rst += ["", "Providers", "---------", ""]
    for p in providers:
        rst += [p["rst"]]

  if subroutines:
    rst += [ "", "Subroutines / functions", "-----------------------", "" ]
    for p in sorted(subroutines.keys()):
        p = subroutines[p]
        if p["name"] in binaries or p["name"] in prog_names:
           continue
        rst += [p["rst"]]

  rst_file = os.path.join('modules', module+".rst")
  write_rst(rst_file, rst)

  for binary, prog in progs:
    p = subroutines.get(prog.lower())
    if p is None:
      continue
    b = os.path.basename(binary)
    rst = [".. _%s:"%(b), "", 
           ".. program:: %s"%(b), "", 
           "="*max(len(b)+1, 8), b, "="*max(len(b)+1, 8), "", ""]
    rst += [line[3:] for line in p["rst"].splitlines()[8:]]
    rst_file = os.path.join('programs', b+".rst")
    write_rst(rst_file, rst)
    generated_programs.add(b)

  return generated_programs



def generate_providers(abs_module):
  """ Reads the IRPF90_man pages and returns a dict of dicts describing the
      providers.
  """
  MODULE = os.path.split(abs_module)[-1]
  module = MODULE.lower()
  if module == "dummy":
    return

  files    = {}
  entities = {}
  mandir = os.path.join(abs_module, 'IRPF90_man') 
  if not os.path.exists(mandir):
    return {}

  for f in sorted(os.listdir(mandir)):
        if f.endswith('.rst'):
          continue
        filename = os.path.join(mandir, f)
        if f not in files:
            files[f] = 0
            name = f.split('.')[0] 
            with open(os.path.join(mandir, name+".rst"), 'r') as g:
              rst = g.read()
            with open(filename, 'r') as f:
                state = 0
                entity = {"decl": [], "doc": [] ,
                    "name": name , "module": module, "rst":rst}
                text=f.read()
                text_old = None
                while text_old != text:
                    text_old = text
                    text = text.replace("$"," :math:`",1).replace("$","` ",1)
                for line in text.splitlines():
                    line = line.rstrip()
                    if line.startswith(".SH Declaration"):
                        state = 1
                        continue
                    elif line.startswith(".nf"): continue
                    elif line.startswith(".ni"): continue
                    elif line.startswith(".P"): continue
                    if line.startswith(".SH Description"):
                        state = 2
                        continue
                    elif line.startswith(".SH File"):
                        state = 3
                        continue
                    if line.startswith(".SH Need"):
                        state = 0
                        continue
                    if line.startswith(".SH Instability"):
                        state = 0
                        continue
                    if line.startswith(".SH Call"):
                        state = 0
                        continue

                    if state == 1:
                        entity["decl"] += [line]
                        # Multi-line declarations (Fortran continuation '&')
                        # would otherwise let a continuation line override
                        # the type decided by the first line.
                        if "type" not in entity:
                            if line.startswith("subroutine") \
                            or line.startswith("function ") \
                            or " function " in line:
                                entity["type"] = 's'
                            else:
                                entity["type"] = 'p'
                    elif state == 2:
                        if line.startswith(".br"):
                          line = "\n\n"
                        entity["doc"] += [line]
                    elif state == 3:
                        if line.startswith(".br"):
                            continue
                        entity["file"] = line.split("/")[-1]
                        try:
                            entity["module"] = line.split("/")[-2]
                        except: pass
                        break

            entities[entity["name"]] = entity

  return entities


def generate_index(entities):

  rst_file = os.path.join('programmers_guide','index_providers.rst')

  rst = [ "Index of Providers",
          "------------------",
          "",
          ".. hlist::",
          ""]

  for e in sorted(entities.keys()):
      e = entities[e]
      # Entities declared in the auto-generated ezfio_interface.irp.f are
      # not documented here: they are the EZFIO parameters of their module
      # and are rendered from EZFIO.cfg in the module page.
      if e.get("file") == "ezfio_interface.irp.f":
          continue
      if e["type"] == 'p':
          rst.append("    * :c:data:`%s`" % (e["name"]))

  rst += [ "","",
           "Index of Subroutines/Functions",
           "------------------------------",
           "",
           ".. hlist::",
           "" ]

  for e in sorted(entities.keys()):
      e = entities[e]
      if e.get("file") == "ezfio_interface.irp.f":
          continue
      if e["type"] == 's':
          rst.append("    * :c:func:`%s`" % (e["name"]))

  rst.append("\n")
  write_rst(rst_file, rst)



def main():

  if "QP_ROOT" in os.environ:
    QP_ROOT=os.environ["QP_ROOT"]
  else:
    QP_ROOT="../../"

  SRC = os.path.join(QP_ROOT, "src")

  entities = {}
  local_entities = {}
  for abs_module in sorted(os.listdir(SRC)):
    if os.path.islink(os.path.join(SRC,abs_module)):
      continue
    abs_module = os.path.join(SRC,abs_module)
    # Collect every entity from every IRPF90_man: provider-only modules
    # have no main, are never built, and only get their man pages inside
    # the IRPF90_man of the programs that NEED them; the owning module of
    # each page is recovered from the .SH File section of the .l file.
    if os.path.isdir( os.path.join(abs_module, "IRPF90_man") ):
      read_entities = generate_providers(abs_module)
      if read_entities:
        local_entities[os.path.basename(abs_module).lower()] = read_entities
        for k in read_entities:
            entities[k] = read_entities[k]

  owned = set(e["module"].lower() for e in entities.values()
              if isinstance(e.get("module"), str))

  generated_modules = set()
  generated_programs = set()
  # Pages that must survive the prune even though this run did not
  # regenerate them. Two cases, both legitimate:
  #   * a module directory that is a symlink (an installed plugin) is
  #     skipped by the guard below, so "the generator declined to look at
  #     it" is not "the module vanished";
  #   * an in-tree plugin under plugins/local that this configuration did
  #     not install (`qp plugins install` chooses a subset) still has a
  #     committed page, because the inventory documents plugins/local as a
  #     whole.
  # Without this, regenerating the docs in any tree where
  # `qp plugins install` has run deletes every committed plugin page.
  protected_modules = set()
  for abs_module in sorted(os.listdir(SRC)):
    abs_module = os.path.join(SRC,abs_module)
    if os.path.islink(abs_module):
      protected_modules.add(os.path.basename(abs_module).lower())
      continue
    base = os.path.basename(abs_module).lower()
    if os.path.exists( os.path.join(abs_module, "README.rst") ) \
       or base in owned:
        generated_programs.update(
            generate_modules(abs_module,entities,local_entities.get(base)))
        generated_modules.add(base)

  plugins_dir = os.path.join(QP_ROOT, "plugins", "local")
  if os.path.isdir(plugins_dir):
    for name in sorted(os.listdir(plugins_dir)):
      if os.path.isdir(os.path.join(plugins_dir, name)):
        protected_modules.add(name.lower())

  plugin_modules, plugin_programs = plugin_inventory(QP_ROOT)

  # Prune module pages for modules that no longer exist in src/ (renamed or
  # merged). generate_modules only overwrites the pages it generates, so a
  # page for a vanished module would otherwise persist forever and keep
  # emitting its stale C-domain declarations. Pages listed in
  # protected_modules belong to modules that exist but were not examined;
  # plugin_modules are inventoried recursively below plugins/.
  moddir = os.path.join('modules')
  if os.path.isdir(moddir):
    for page in sorted(os.listdir(moddir)):
      if (page.endswith('.rst') and page[:-4] not in generated_modules
          and page[:-4] not in protected_modules
          and page[:-4] not in plugin_modules):
        os.remove(os.path.join(moddir, page))

  progdir = os.path.join('programs')
  if os.path.isdir(progdir):
    for page in sorted(os.listdir(progdir)):
      if (page.endswith('.rst') and page[:-4] not in generated_programs
          and page[:-4] not in plugin_programs):
        os.remove(os.path.join(progdir, page))

  generate_index(entities)

if __name__ == '__main__':
  main()

