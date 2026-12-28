# Helper for declaring one geolio module as its own CMake target.
#
# Every module under src/geolio/<module> owns a CMakeLists.txt that calls this
# function.  The module becomes an OBJECT library (INTERFACE for header-only
# modules) named <PROJECT_NAME>_<module> with the alias <PROJECT_NAME>::<module>,
# so that dependencies can be expressed with ordinary target_link_libraries()
# calls and are checked by CMake at configure time.  The final shared library
# Geolio::geolio links all enabled module targets, so consumers and apps still
# link a single target.
#
# Usage:
#   geolio_add_module(<module>
#       [HEADER_ONLY]
#       [SOURCES <files...>]
#       [DEPENDS <module>...])
#
# When SOURCES is omitted, all *.cpp files below the module directory are used.

include_guard(GLOBAL)

function(geolio_add_module module)
    cmake_parse_arguments(GM "HEADER_ONLY" "" "DEPENDS;SOURCES" ${ARGN})
    if(GM_UNPARSED_ARGUMENTS)
        message(FATAL_ERROR
                "geolio_add_module(${module}): unexpected arguments: ${GM_UNPARSED_ARGUMENTS}")
    endif()

    set(module_target "${PROJECT_NAME}_${module}")
    if(TARGET ${module_target})
        message(FATAL_ERROR "geolio_add_module(${module}): target ${module_target} already exists")
    endif()

    foreach(dep IN LISTS GM_DEPENDS)
        if(NOT TARGET ${PROJECT_NAME}::${dep})
            message(FATAL_ERROR
                    "geolio module '${module}' depends on module '${dep}', which is not enabled. "
                    "Make sure '${dep}' is added before '${module}' and that its own build "
                    "condition is satisfied.")
        endif()
    endforeach()

    if(GM_HEADER_ONLY)
        if(GM_SOURCES)
            message(FATAL_ERROR
                    "geolio_add_module(${module}): HEADER_ONLY modules cannot declare SOURCES")
        endif()
        add_library(${module_target} INTERFACE)
        set(module_scope INTERFACE)
    else()
        if(GM_SOURCES)
            set(module_sources ${GM_SOURCES})
        else()
            # CONFIGURE_DEPENDS makes the build system re-glob when a source is
            # added or removed, which plain file(GLOB) does not.
            file(GLOB_RECURSE module_sources CONFIGURE_DEPENDS
                    "${CMAKE_CURRENT_SOURCE_DIR}/*.cpp")
        endif()
        if(NOT module_sources)
            message(FATAL_ERROR "geolio_add_module(${module}): no .cpp sources found")
        endif()
        add_library(${module_target} OBJECT ${module_sources})
        # Eigen-heavy translation units can exceed the COFF section limit in MSVC Debug builds (C1128).
        if(MSVC)
            target_compile_options(${module_target} PRIVATE $<$<COMPILE_LANGUAGE:CXX>:/bigobj>)
        endif()
        # The objects are linked into the shared Geolio library, so they must be
        # position independent on platforms where that is not the default.
        set_target_properties(${module_target} PROPERTIES
                POSITION_INDEPENDENT_CODE ON)
        set(module_scope PUBLIC)
    endif()

    add_library(${PROJECT_NAME}::${module} ALIAS ${module_target})

    # Public headers are included as <geolio/...>, rooted at <repo>/src.  Every
    # module exposes the same include root, mirroring the old single-target build.
    target_include_directories(${module_target} ${module_scope}
            $<BUILD_INTERFACE:${GEOLIO_INCLUDE_ROOT}>
            $<INSTALL_INTERFACE:include>)

    # Third-party headers (Geogram, Eigen, spdlog, ...) are public requirements
    # of every module, exactly as before.
    target_link_libraries(${module_target} ${module_scope} ${PROJECT_NAME}::third_party)

    foreach(dep IN LISTS GM_DEPENDS)
        target_link_libraries(${module_target} ${module_scope} ${PROJECT_NAME}::${dep})
    endforeach()

    set_target_properties(${module_target} PROPERTIES FOLDER "${PROJECT_NAME}Libs")

    set_property(GLOBAL APPEND PROPERTY GEOLIO_MODULE_TARGETS ${module_target})
endfunction()
