# Matching uses only the shared triangle topology, even without CoMISo.
geolio_add_module(CrossFieldMatching SOURCES cross_field_matching.cpp DEPENDS mesh)

if(GEOLIO_ENABLE_COMISO)
    geolio_add_module(MIQ SOURCES miq.cpp miq_surface.cpp DEPENDS NRosy CrossFieldMatching)
endif()
