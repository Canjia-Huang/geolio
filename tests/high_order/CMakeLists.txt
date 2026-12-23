if(NOT TARGET ${PROJECT_NAME}::high_order)
    return()
endif()
geolio_add_module_tests(high_order)
