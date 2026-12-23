# MIQ tests exist only when the MIQ module does (GEOLIO_ENABLE_COMISO=ON).
if(NOT TARGET ${PROJECT_NAME}::MIQ)
    return()
endif()
geolio_add_module_tests(MIQ)
