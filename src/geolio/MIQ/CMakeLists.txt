# MIQ is built exactly when GEOLIO_ENABLE_COMISO is ON: CoMISo is its solver
# backend and libigl is required alongside it.  There is no separate MIQ option.
if(NOT GEOLIO_ENABLE_COMISO)
    return()
endif()

# CoMISo, libigl and their feature macros are provided by Geolio::third_party
# (see third_party/CMakeLists.txt), which geolio_add_module() links publicly.
geolio_add_module(MIQ)
