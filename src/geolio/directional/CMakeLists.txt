# Keep the optional CoMISo source out of the always-built directional target.
file(GLOB_RECURSE directional_sources CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/*.cpp")
list(REMOVE_ITEM directional_sources "${CMAKE_CURRENT_SOURCE_DIR}/nrosy_field.cpp")
geolio_add_module(directional SOURCES ${directional_sources} DEPENDS common)

if(GEOLIO_ENABLE_COMISO)
    geolio_add_module(NRosy SOURCES nrosy_field.cpp DEPENDS common)
endif()
