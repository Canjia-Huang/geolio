if(NOT TARGET ${PROJECT_NAME}::mesh)
    return()
endif()
geolio_add_module_tests(mesh)
