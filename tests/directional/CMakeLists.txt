if(NOT TARGET ${PROJECT_NAME}::directional)
    return()
endif()
geolio_add_module_tests(directional)
