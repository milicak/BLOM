dimension_mixed_layer_restrat_2d = configure_file(
  output: 'dimensions.F',
  command: [blom_dims,
    '-n', '1',
    '-k', '20',
    '-d', meson.source_root() / 'bld'/ 'mixed_layer_restrat_2d'])

configure_file(input: 'limits',
               output: 'limits',
               copy: true)

mixed_layer_restrat_2d = executable('mixed_layer_restrat_2d_blom',
                   sources, dimension_mixed_layer_restrat_2d,
                   include_directories: includes,
                   dependencies: deps,
                   build_by_default: false,
                   link_language: 'fortran')

test('run mixed_layer_restrat_2d', mixed_layer_restrat_2d,
     is_parallel: false,
     should_fail: false,
     workdir: meson.current_build_dir(),
     suite: 'mixed_layer_restrat_2d',
     timeout: 900)

