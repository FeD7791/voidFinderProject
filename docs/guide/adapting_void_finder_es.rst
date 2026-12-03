.. _guide-adapting-es:

Adaptación de un void finder (español)
=======================================

Instrucciones para incorporar un nuevo void finder al toolkit, pensadas para
usarse como *prompt* con un asistente (Claude Code) o como checklist manual.
Reemplazar las variables del encabezado antes de usarlo.
Versión en inglés: :ref:`guide-adapting`.

.. code-block:: text

   Instrucciones: Adaptación de un Void Finder a VoidFinderToolkit

   Variables:
     VF          = <nombre corto del void finder, ej. versus>
     CLASE       = <nombre de la clase, ej. VersusVoidFinder>
     REPO_VF     = <fork público del void finder, ej. https://github.com/FeD7791/VFTK-VERSUS>
     REF_PREVIA  = <implementación previa a revisar, si existe>

   Repositorios:
     - Destino (toolkit):       /home/jorgefederico/voidFinderProject   (rama actual; no tocar main)
     - Creador de imágenes:     /home/jorgefederico/vftk_images_project
     - Código del void finder:  REPO_VF (fork propio; se taggea para fijar la versión)
     - Implementación previa:   REF_PREVIA (solo lectura; referencia, no se copia)

   Entornos Python:
     - Toolkit: conda env `vftk_env` (~/miniconda3/envs/vftk_env/bin/python)
     - Creador de imágenes: necesita attrs y google-api-python-client
       (crear venv en el scratchpad si no hay `uv`)

   ----------------------------------------------------------------------------
   1. Análisis (antes de escribir código)
   ----------------------------------------------------------------------------
     - Leer voidfindertk/core/finders/vfinder_abc.py (VoidFinderABC / FileBasedVoidFinderABC).
     - Leer al menos dos finders ya adaptados como referencia de estilo
       (pylians, epaillasvf, avism) y sus tests.
     - De REPO_VF determinar:
         a) Entradas: parámetros del constructor y del método de búsqueda.
         b) Uso: cómo se le pasan los datos y cómo se ejecuta (API Python, CLI, binario).
         c) Salida: qué atributos/archivos produce y en qué unidades/convención.
         d) Mapeo a VoidFinderABC: centers, tracers_in_voids, extra (radius como mínimo).
     - Si existe REF_PREVIA: diagnosticar qué cumple y qué no de estas reglas,
       y qué conviene conservar (p. ej. una conversión validada).

   ----------------------------------------------------------------------------
   2. Clase del void finder (voidfindertk/VF/_VF.py)
   ----------------------------------------------------------------------------
     - Clase con attrs: @attrs.define(repr=False, kw_only=True), hereda de
       FileBasedVoidFinderABC (o VoidFinderABC si no usa archivos).
     - Atributos:
         - Los heredados de vfinder_abc.py (environment, workdir, ...).
         - Uno por cada parámetro nativo del void finder, con su NOMBRE NATIVO,
           privado con alias y @property de solo lectura
           (ej. _cellsize = attrs.field(default=4.0, alias="cellsize")).
         - Lo que depende de los datos (tamaño/centro de caja, etc.) va
           init=False y se infiere del Box en preprocess.
     - __attrs_post_init__: solo super().__attrs_post_init__() (el entorno lo
       inicializa la clase base a partir de VOID_FINDER_MODELS).
     - Métodos:
         - preprocess(box): toma lo necesario del Box y escribe las entradas.
         - model_find(box): escribe parámetros y ejecuta con self._env
           (run / python / mpirun). Devuelve {"box": box}.
         - build_voids(model_find_parameters): lee las salidas y devuelve
           (tracers_in_voids, centers, extra).
         - _recover_files(box=None): box = self._load_box() si es None, luego
           reutiliza build_voids. Permite build_from_existing_files().
     - Docstring estilo numpydoc con los parámetros y su significado físico.

   ----------------------------------------------------------------------------
   3. Módulos auxiliares (voidfindertk/VF/)
   ----------------------------------------------------------------------------
     - __init__.py     : exporta CLASE.
     - _VF.py          : la clase y un FILENAMES (attrs frozen) con los nombres de archivos.
     - _wrapper.py     : funciones para preprocess/model_find (guardar entradas,
                         armar archivo de parámetros, copiar _run.py).
     - _postprocess.py : funciones para build_voids (leer salidas, asignar trazadores).
     - _run.py         : solo si el void finder se ejecuta como script Python.
                         Lo mínimo para replicar el uso documentado upstream;
                         guardar las salidas con los mismos nombres/formato que
                         la CLI upstream cuando exista.

   ----------------------------------------------------------------------------
   4. Registro en el toolkit
   ----------------------------------------------------------------------------
     - voidfindertk/environments/images.py: FileImages.VF_001 (name, version,
       id de Drive, sha256, container_exe_path o container_python_path).
     - voidfindertk/core/finders/vfinder_abc.py: VOID_FINDER_MODELS["CLASE"].

   ----------------------------------------------------------------------------
   5. Imagen (repo creador de imágenes)
   ----------------------------------------------------------------------------
     - Tag en REPO_VF (ej. v0.0.1): esa es la versión de la imagen.
       Push del tag autorizado por estas instrucciones.
     - Agregar entrada en src/vftk_images/repositories.toml.
     - Crear src/vftk_images/VF.py siguiendo los existentes (pylians.py, epaillasvf.py):
         - Fijar versiones de TODAS las dependencias, incluidas las que upstream
           trae sin versión (dependencias git -> pinear commit).
         - Sin -march=native (la imagen debe correr en cualquier x86_64).
         - %runscript 'exec "$@"' (sin cd); %test con un import mínimo.
     - Generar el .def, construir el .sif (en segundo plano) y anotar el sha256.
     - Test en tests/vftk_images/test_VF.py: apptainer test + un caso sintético
       (caja uniforme con una esfera vacía conocida que el void finder debe encontrar).
     - Subida a Google Drive: verificar credenciales (credentials.json/token.json).
       Si faltan o requiere login, DETENERSE y pedirme que lo haga.
       Luego completar id y sha256 en FileImages.

   ----------------------------------------------------------------------------
   6. Tests en el toolkit (tests/VF/test_VF.py)
   ----------------------------------------------------------------------------
     - Unitarios sin Apptainer: funciones de _postprocess y preprocess.
     - Con Apptainer (skipif si no está): entorno por defecto, búsqueda de la
       esfera vacía (centro y radio con tolerancia), recuperación con
       build_from_existing_files.
     - Si la asignación de trazadores depende de una malla, verificarla una vez
       contra la malla real del void finder (script ad hoc en el scratchpad).
     - Correr también las suites afectadas y comparar fallas antes/después del
       cambio para separar regresiones de fallas preexistentes.

   ----------------------------------------------------------------------------
   Reglas
   ----------------------------------------------------------------------------
     - Código mínimo: sin validaciones, salvo en métodos donde interactúa el usuario.
     - Usar siempre las herramientas de la librería; si una función ya existe en
       otro finder y es genérica, moverla a utils y reutilizarla.
     - Imports solo al inicio del módulo.
     - Sin try/except salvo que sea imprescindible (p. ej. capturar fallas de
       ejecución del algoritmo).
     - Los scripts _run*.py corren solo dentro del entorno del void finder
       (imagen o Host(python_env=...)). Pueden importar sus librerías, pero nunca
       se importan desde voidfindertk, y esas librerías no van en los
       requerimientos del toolkit.
     - No hacer commits ni push al toolkit sin que lo pida.

   ----------------------------------------------------------------------------
   Entregables
   ----------------------------------------------------------------------------
     - Diagnóstico de REF_PREVIA frente a estas reglas.
     - Módulo voidfindertk/VF/, registro en FileImages y VOID_FINDER_MODELS, tests.
     - Generador de imagen + .def + test en el repo de imágenes; tag en REPO_VF.
     - Resumen final: versión/tag, sha256, estado de la subida, tests que
       pasaron y los que fallan (indicando si son preexistentes).
