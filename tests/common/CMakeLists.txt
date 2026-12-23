if(NOT TARGET ${PROJECT_NAME}::common)
    return()
endif()
geolio_add_module_tests(common)
