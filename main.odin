package ovasp

import hm "core:container/handle_map"
import "core:fmt"
import "core:io"
import la "core:math/linalg"
import "core:mem"
import "core:os"
import "core:reflect"
import "core:slice"
import "core:strconv"
import "core:strings"
import "core:text/table"

Vec3 :: #type [3]f32

Element :: enum {
	Fe,
	N,
	Ni,
	Al,
	Si,
	C,
	Unknown,
}

Site :: struct {
	pos:    Vec3,
	specie: Element,
}

Geometry :: struct {
	a:     Vec3,
	b:     Vec3,
	c:     Vec3,
	sites: []Site,
}

Crystall :: struct {
	geom: Geometry,
	ene:  f32,
}

Bain :: #type #soa[]Crystall

Error_Parse :: struct {
	msg: string,
}

Error :: union {
	os.Error,
	Error_Parse,
	mem.Allocator_Error,
}

parse_geometry_file :: proc(path: string) -> (geom: Geometry, err: Error) {
	data := os.read_entire_file(path, context.allocator) or_return
	content := string(data)

	// parse scale_vec
	scale_vec: Vec3
	line, iter_ok := strings.split_lines_iterator(&content)
	if iter_ok == false do return {}, Error_Parse{"1"}
	{
		line, iter_ok = strings.split_lines_iterator(&content)
		if iter_ok == false do return {}, Error_Parse{"2"}
		scales_str := strings.fields(line)
		if len(scales_str) == 1 {
			scale, ok := strconv.parse_f32(scales_str[0])
			assert(ok)
			scale_vec[0] = scale
			scale_vec[1] = scale
			scale_vec[2] = scale
		} else if len(scales_str) == 3 {
			ok: bool
			scale_vec[0], ok = strconv.parse_f32(scales_str[0])
			assert(ok)
			scale_vec[1], ok = strconv.parse_f32(scales_str[1])
			assert(ok)
			scale_vec[2], ok = strconv.parse_f32(scales_str[2])
			assert(ok)
		} else {
			return {}, Error_Parse{"3"}
		}
	}

	parse_vec3 :: proc(content: ^string) -> (v: Vec3, err: Error) {
		line, iter_ok := strings.split_lines_iterator(content)
		if iter_ok == false do return {}, Error_Parse{"4"}
		fields := strings.fields(line)
		if len(fields) != 3 {
			return {}, Error_Parse{"5"}
		}
		ok: bool
		v[0], ok = strconv.parse_f32(fields[0])
		if ok == false do return {}, Error_Parse{"6"}
		v[1], ok = strconv.parse_f32(fields[1])
		if ok == false do return {}, Error_Parse{"7"}
		v[2], ok = strconv.parse_f32(fields[2])
		if ok == false do return {}, Error_Parse{"8"}
		return v, nil
	}

	geom.a = parse_vec3(&content) or_return
	geom.b = parse_vec3(&content) or_return
	geom.c = parse_vec3(&content) or_return

	geom.a *= scale_vec[0]
	geom.b *= scale_vec[1]
	geom.c *= scale_vec[2]

	line, iter_ok = strings.split_lines_iterator(&content)
	if iter_ok == false do return {}, Error_Parse{"8"}
	line = strings.trim_space(line)
	is_specie_names_included :=
		(i32(line[0]) >= 65 && i32(line[0]) <= 90) || (i32(line[0]) >= 97 && i32(line[0]) <= 122)

	species: []Element
	if is_specie_names_included {
		species_dyn: [dynamic]Element
		atom_names := strings.fields(line)
		for name in atom_names {
			specie, ok := reflect.enum_from_name(Element, name)
			if ok == false do return Geometry{}, Error_Parse{"9"}
			append(&species_dyn, specie)
		}
		species = species_dyn[:]
	}

	species_count: []int
	{
		if is_specie_names_included {
			line, iter_ok = strings.split_lines_iterator(&content)
			if iter_ok == false do return {}, Error_Parse{"8"}
		}
		species_count_dyn: [dynamic]int
		fields := strings.fields(line)
		for count_str in fields {
			count, ok := strconv.parse_int(count_str, 10)
			if ok == false do return {}, Error_Parse{"5"}
			append(&species_count_dyn, count)
		}
		species_count = species_count_dyn[:]
	}

	is_cartesian: bool
	{
		line, iter_ok = strings.split_lines_iterator(&content)
		if iter_ok == false do return {}, Error_Parse{"11"}
		if strings.has_prefix(line, "S") {
			line, iter_ok = strings.split_lines_iterator(&content)
			if iter_ok == false do return {}, Error_Parse{"12"}
		}
		is_cartesian =
			strings.has_prefix(line, "C") ||
			strings.has_prefix(line, "c") ||
			strings.has_prefix(line, "k") ||
			strings.has_prefix(line, "K")
	}

	{
		atoms: [dynamic]Site
		for specie, i in species {
			for number in 0 ..< species_count[i] {
				pos := parse_vec3(&content) or_return
				if is_cartesian == false {
					pos[0] *= geom.a[0]
					pos[1] *= geom.b[1]
					pos[2] *= geom.c[2]
				}
				append(&atoms, Site{pos, specie})
			}
		}
		// fmt.printfln("atoms: {}", atoms)
		geom.sites = atoms[:]
	}
	line, iter_ok = strings.split_lines_iterator(&content)
	// if iter_ok == true && strings.trim_space(line) != "" do return {}, Error_Parse{"13"}
	return geom, nil
}

parse_outcar :: proc(path: string) -> (ene: f32, err: Error) {
	f := os.open(path, {.Read}) or_return
	search_string :: "free  energy   TOTEN  ="
	CHUNK_SIZE :: mem.DEFAULT_PAGE_SIZE + len(search_string) + 10
	chunk: [CHUNK_SIZE + len(search_string)]byte
	i := -1
	for {
		// TODO: limit number of try
		os.seek(f, CHUNK_SIZE * i64(i), .End) or_return
		n := os.read(f, chunk[:CHUNK_SIZE]) or_return
		indx := strings.index(string(chunk[:]), search_string)
		if indx != -1 {
			ok: bool
			line := string(chunk[indx:])
			end_of_the_line := strings.index(line, "\n")
			line = line[:end_of_the_line]
			line = strings.trim_space(line)
			fields := strings.fields(line)
			if len(fields) != 6 do return 0, Error_Parse{}
			ene, ok = strconv.parse_f32(fields[4])
			if ok == false do return 0, Error_Parse{}
			return ene, nil
		}
		i -= 1
	}
	return 0, Error_Parse{}
}

parse_crystal :: proc(dir_path: string) -> (crystl: Crystall, err: Error) {
	geom_path := os.join_path({dir_path, "CONTCAR"}, context.allocator) or_return
	outcar_path := os.join_path({dir_path, "OUTCAR"}, context.allocator) or_return
	geom := parse_geometry_file(geom_path) or_return
	ene := parse_outcar(outcar_path) or_return
	return Crystall{geom, ene}, nil
}

// load_bain :: proc(dir_path: string, glob: string) -> (crys: Bain, err: Error) {
//     crys_dyn: [dynamic]Crystall
//     files := os.read_all_directory_by_path(dir_path, context.allocator) or_return
//     for f in files {
//         if os.is_dir(f.fullpath) {
//             crystal := parse_crystal(f.fullpath) or_continue
//             append(&crys_dyn, crystal)
//         }
//     }
//     return crys_dyn[:], nil
// }

print_geometry :: proc(geom: Geometry) {
	ni_count := 0
	al_count := 0
	for s in geom.sites {
		if s.specie == .Ni do ni_count += 1
		else if s.specie == .Al do al_count += 1
		else do assert(false, "Not Implemented")
	}
	fmt.printfln("a={} b={} c={}", geom.a, geom.b, geom.c)
	fmt.printfln("Ni:{} Al:{}", ni_count, al_count)
	fmt.println("---------------------------------")
	stdout := table.stdio_writer()
	tbl := table.init(&table.Table{})
	defer table.destroy(tbl)
	table.padding(tbl, 0, 1)
	for s in geom.sites {
		table.row(tbl, s.pos.x, s.pos.y, s.pos.z, s.specie)
	}
	table.build(tbl, table.unicode_width_proc)
	for row in 0 ..< tbl.nr_rows {
		for col in 0 ..< tbl.nr_cols {
			table.write_table_cell(stdout, tbl, row, col)
		}
		io.write_byte(stdout, '\n')
	}
	fmt.println()
}

write_geometry_file :: proc(geom: Geometry, file_path: string) -> os.Error {
	sb := strings.builder_make()
	fmt.sbprintln(&sb, "ovasp")
	fmt.sbprintln(&sb, "1")
	// TODO: use text/table
	fmt.sbprintfln(&sb, "{:.16f} {:.16f} {:.16f}", geom.a.x, geom.a.y, geom.a.z)
	fmt.sbprintfln(&sb, "{:.16f} {:.16f} {:.16f}", geom.b.x, geom.b.y, geom.b.z)
	fmt.sbprintfln(&sb, "{:.16f} {:.16f} {:.16f}", geom.c.x, geom.c.y, geom.c.z)
	species_count: [Element]int
	for s in geom.sites {
		species_count[s.specie] += 1
	}
	i := 0
	for c, s in species_count {
		i += 1
		if c == 0 do continue
		fmt.sbprintf(&sb, "{}", s)
		if i != len(species_count) - 1 {
			fmt.sbprint(&sb, " ")
		}
	}
	fmt.sbprintln(&sb)
	i = 0
	for c, _ in species_count {
		i += 1
		if c == 0 do continue

		fmt.sbprintf(&sb, "{}", c)

		if i != len(species_count) {
			fmt.sbprint(&sb, " ")
		}
	}
	fmt.sbprintln(&sb)

	fmt.sbprintln(&sb, "Cartesian")

	fmt.println("---------------------------------")
	fmt.println(strings.to_string(sb))
	fmt.println(geom.sites)
	fmt.println("---------------------------------")
	for s in geom.sites {
		for s2 in geom.sites {
			fmt.sbprintfln(&sb, "{:.16f} {:.16f} {:.16f}", s.pos.x, s.pos.y, s.pos.z)
		}
	}

	f := os.open(file_path, {.Create, .Write, .Trunc}) or_return
	fmt.fprint(f, strings.to_string(sb), flush = true)
	os.close(f) or_return
	return nil
}

main :: proc() {
	file_path := "tests/poscar_examples/POSCAR_scale_scalar_two_atoms"
	geom, parse_err := parse_geometry_file(file_path)
	if parse_err != nil {
		fmt.eprintfln("Failed to parse {}: {}", file_path, parse_err)
	}
	visualize_geometry(geom)
	// write_err := write_geometry_file(geom, "POSCAR_write_test")
	// if write_err != nil {
	// 	fmt.eprintfln("Failed to write to {}: {}", "POSCAR_write_test", write_err)
	// }
}
