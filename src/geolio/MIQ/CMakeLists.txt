# Matching uses only the Geogram facet adjacency, even without CoMISo.
geolio_add_module(CrossFieldMatching SOURCES cross_field_matching.cpp DEPENDS common)

if(GEOLIO_ENABLE_COMISO)
    geolio_add_module(MIQ SOURCES miq.cpp DEPENDS NRosy CrossFieldMatching)
endif()
