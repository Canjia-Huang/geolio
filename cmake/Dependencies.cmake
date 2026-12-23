if(COMMAND geolio_begin_file)
    geolio_begin_file()
endif()

if(NOT TARGET Geogram::geogram)
    include(Geogram)
endif()
if (NOT TARGET Eigen3::Eigen)
    include(Eigen)
endif()

if(COMMAND geolio_end_file)
    geolio_end_file()
endif()