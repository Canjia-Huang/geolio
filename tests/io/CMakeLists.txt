if(NOT TARGET ${PROJECT_NAME}::io)
    return()
endif()
geolio_add_module_tests(io)
