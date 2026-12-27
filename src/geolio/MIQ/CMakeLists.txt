# Both field algorithms borrow the same validated triangle topology. Matching
# needs only Eigen and Geogram, so keep it available without the integer solver.
geolio_add_module(MIQSurface SOURCES details/surface.cpp DEPENDS common)
geolio_add_module(CrossFieldMatching SOURCES cross_field_matching.cpp DEPENDS MIQSurface)

if(GEOLIO_ENABLE_COMISO)
    geolio_add_module(NRosy SOURCES nrosy.cpp DEPENDS MIQSurface)
    geolio_add_module(MIQ
            SOURCES details/miq.cpp mixed_integer_quadrangulation.cpp
            DEPENDS NRosy CrossFieldMatching)
endif()
