if(NOT TARGET ${PROJECT_NAME}::LpCVT)
    return()
endif()
geolio_add_module_tests(LpCVT)
