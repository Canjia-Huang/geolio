if(NOT TARGET ${PROJECT_NAME}::motorcycle)
    return()
endif()
geolio_add_module_tests(motorcycle)
