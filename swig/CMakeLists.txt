include(OpenEyeSWIG)

openeye_add_swig_module(
    NAME vallischem
    SWIG_FILE vallischem.i
    LINK_LIBS vallischem
    PYTHON_OUTPUT_DIR ${CMAKE_SOURCE_DIR}/python/vallischem
    STABLE_ABI ${VALLISCHEM_USE_STABLE_ABI}
    SWIG_FLAGS "-doxygen"
    EXPECTED_LIB_VARS
        OECHEM_LIBRARY OESYSTEM_LIBRARY OEPLATFORM_LIBRARY
        OEMATH_LIBRARY OEZSTD_LIBRARY
    INIT_PY ${CMAKE_SOURCE_DIR}/python/vallischem/__init__.py
)
