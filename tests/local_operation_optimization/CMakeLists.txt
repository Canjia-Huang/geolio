if(NOT TARGET ${PROJECT_NAME}::local_operation_optimization)
    return()
endif()
geolio_add_module_tests(local_operation_optimization)
