if(NOT TARGET ${PROJECT_NAME}::geobox)
    return()
endif()
geolio_add_module_tests(geobox)
