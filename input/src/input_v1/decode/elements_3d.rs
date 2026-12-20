//! The 3D (`ndm: 3`) element decoder — see `elements_2d.rs`; this one calls
//! the `Domain3`/`Element3`/`Friction3`/`FiberSection3` constructors.

use carapace_core::model::{
    Axis3, Diaphragm, DiaphragmLayout, DispBeamColumn3, Domain3, ElasticBeamColumn3, Element3,
    Element3Id, ElementLoad3, Fiber, Fiber3, FiberSection, FiberSection3, FiberWall, FloorNode,
    ForceBeamColumn3, Friction3, GeomTransf3, JoistFloor, Material, Node3Id, Shell3, Shell4,
    ShellModifiers, ShellSection, ShellT3, ShellT3Integration, StudWall, Truss3, WallLoad,
    WallOutOfPlane, ZeroLength3, ZeroLengthSection3,
};

use super::shared::{
    add_equal_dofs, add_linear_constraints, add_nodes, add_rigid_diaphragms, add_rigid_links,
    build_fiber_section, check_fibers, decode_stud_wall_row, finish, friction_by_row,
    integration_of, joint_offsets_by_row, material_lookup, materials_by_row, node_lookup,
    orientations_by_row, reject_tables, releases_by_row, shear_by_row, stud_wall_error,
    wall_load_plan, ElementIds,
};
use crate::input_v1::error::DecodeError;
use crate::input_v1::materials::resolve_materials;
use crate::input_v1::model_output::ModelOutput;
use crate::input_v1::session::Session3;
use crate::input_v1::tables::{
    Axis3Spec, ElementKind, ElementLoadSpec, NodeTable, Shell3Table, Shell4Table, ShellSectionSpec,
    ShellT3IntegrationSpec, ShellT3Table, StudWallSpec, TransformSpec3, ZeroLengthSectionTable,
    ZeroLengthTable,
};
use crate::input_v1::CarapaceInputV1;

const NDM: u8 = 3;

pub(super) fn decode(input: CarapaceInputV1) -> Result<Session3, DecodeError> {
    reject_tables(&[
        (
            "elastic_beam_columns_2d",
            input.elastic_beam_columns_2d.node_i.is_empty(),
        ),
        (
            "disp_beam_columns_2d",
            input.disp_beam_columns_2d.node_i.is_empty(),
        ),
        (
            "force_beam_columns_2d",
            input.force_beam_columns_2d.node_i.is_empty(),
        ),
        ("plane_materials", input.plane_materials.is_empty()),
        ("embedded_bars", input.embedded_bars.is_empty()),
        (
            "triangles",
            input.triangles.thickness.is_empty() && input.triangles.node_ids.is_empty(),
        ),
        (
            "quads",
            input.quads.thickness.is_empty() && input.quads.node_ids.is_empty(),
        ),
    ])?;
    check_fibers(&input.fibers, NDM)?;
    let materials = resolve_materials(&input.materials)?;
    let material_at = material_lookup(&materials);

    let mut domain = Domain3::new();
    let node_ids = add_nodes(&mut domain, &input.nodes)?;
    let node_at = node_lookup(&node_ids);
    add_equal_dofs(&mut domain, &input.equal_dofs, &node_at)?;
    add_rigid_diaphragms(
        &input.rigid_diaphragms,
        NDM,
        &node_at,
        |retained, constrained, normal| {
            let normal = match normal {
                Axis3Spec::X => Axis3::X,
                Axis3Spec::Y => Axis3::Y,
                Axis3Spec::Z => Axis3::Z,
            };
            domain.rigid_diaphragm_about(retained, constrained, normal)
        },
    )?;
    add_rigid_links(&input.rigid_links, &node_at, |master, slave| {
        domain.rigid_link(master, slave)
    })?;
    add_linear_constraints(&mut domain, &input.linear_constraints, &node_at)?;
    let fiber_section_at = |section: u32| -> Result<Vec<Fiber3>, DecodeError> {
        build_fiber_section(&input.fibers, section, &material_at, |i, material| {
            Fiber3::new(
                input.fibers.y[i],
                input.fibers.z[i],
                input.fibers.area[i],
                material,
            )
        })
    };

    let mut elements = ElementIds::new();

    let table = &input.trusses;
    let mut ids = Vec::with_capacity(table.node_i.len());
    for i in 0..table.node_i.len() {
        let element = Truss3::new(
            node_at(table.node_i[i], "trusses")?,
            node_at(table.node_j[i], "trusses")?,
            table.area[i],
            material_at(table.material[i], "trusses")?,
        )
        .with_density(table.density[i]);
        ids.push(domain.add_element(Element3::Truss3(element)));
    }
    elements.set(ElementKind::Truss, ids);

    let table = &input.elastic_beam_columns_3d;
    let mut ids = Vec::with_capacity(table.node_i.len());
    let offsets = joint_offsets_by_row::<3>(
        &table.joint_offsets,
        table.node_i.len(),
        "elastic_beam_columns_3d",
    )?;
    let releases = releases_by_row(
        &table.releases,
        table.node_i.len(),
        NDM,
        "elastic_beam_columns_3d",
    )?;
    let shear = shear_by_row(
        &table.shear,
        table.node_i.len(),
        Some(&table.g),
        "elastic_beam_columns_3d",
    )?;
    for i in 0..table.node_i.len() {
        let element = ElasticBeamColumn3::new(
            node_at(table.node_i[i], "elastic_beam_columns_3d")?,
            node_at(table.node_j[i], "elastic_beam_columns_3d")?,
            table.e[i],
            table.g[i],
            table.a[i],
            table.j[i],
            table.iy[i],
            table.iz[i],
            transform_of(table.transform[i]),
        )
        .with_density(table.density[i])
        .with_releases(releases[i].0, releases[i].1)
        .with_joint_offsets(offsets[i])
        .with_shear(shear[i]);
        ids.push(domain.add_element(Element3::ElasticBeamColumn3(element)));
    }
    elements.set(ElementKind::ElasticBeamColumn3d, ids);

    let table = &input.disp_beam_columns_3d;
    let mut ids = Vec::with_capacity(table.node_i.len());
    let offsets = joint_offsets_by_row::<3>(
        &table.joint_offsets,
        table.node_i.len(),
        "disp_beam_columns_3d",
    )?;
    for (i, &offset) in offsets.iter().enumerate() {
        let element = DispBeamColumn3::new(
            node_at(table.node_i[i], "disp_beam_columns_3d")?,
            node_at(table.node_j[i], "disp_beam_columns_3d")?,
            table.g[i],
            table.j[i],
            table.vec_xz[i],
            fiber_section_at(table.fiber_section[i])?,
            integration_of(table.integration[i]),
        )
        .with_density(table.density[i])
        .with_joint_offsets(offset);
        ids.push(domain.add_element(Element3::DispBeamColumn3(element)));
    }
    elements.set(ElementKind::DispBeamColumn3d, ids);

    let table = &input.force_beam_columns_3d;
    let mut ids = Vec::with_capacity(table.node_i.len());
    for i in 0..table.node_i.len() {
        let element = ForceBeamColumn3::new(
            node_at(table.node_i[i], "force_beam_columns_3d")?,
            node_at(table.node_j[i], "force_beam_columns_3d")?,
            table.g[i],
            table.j[i],
            table.vec_xz[i],
            fiber_section_at(table.fiber_section[i])?,
            integration_of(table.integration[i]),
        )
        .with_density(table.density[i]);
        ids.push(domain.add_element(Element3::ForceBeamColumn3(element)));
    }
    elements.set(ElementKind::ForceBeamColumn3d, ids);

    elements.set(
        ElementKind::ZeroLength,
        add_zero_lengths(&mut domain, &input.zero_lengths, &node_at, &material_at)?,
    );
    elements.set(
        ElementKind::ZeroLengthSection,
        add_zero_length_sections(
            &mut domain,
            &input.zero_length_sections,
            &node_at,
            &material_at,
            &fiber_section_at,
        )?,
    );

    let shell_sections = resolve_shell_sections(&input.shell_sections)?;
    elements.set(
        ElementKind::Shell3,
        add_shell3s(&mut domain, &input.shell3s, &node_at, &shell_sections)?,
    );
    elements.set(
        ElementKind::ShellT3,
        add_shell_t3s(&mut domain, &input.shell_t3s, &node_at, &shell_sections)?,
    );
    elements.set(
        ElementKind::Shell4,
        add_shell4s(&mut domain, &input.shell4s, &node_at, &shell_sections)?,
    );

    let wall_plan = wall_load_plan(&input, input.stud_walls.len())?;
    elements.set(
        ElementKind::StudWall,
        decode_stud_walls3(
            &mut domain,
            &input.stud_walls,
            &input.nodes,
            &node_at,
            &wall_plan.cases,
            input.sequence.stages.iter().any(|s| {
                matches!(
                    s,
                    crate::input_v1::sequence::StageSpec::InstallSheathing { .. }
                )
            }),
        )?,
    );
    elements.set(
        ElementKind::FiberWall,
        add_fiber_walls(&mut domain, &input, &node_at, &material_at)?,
    );
    elements.set(
        ElementKind::Diaphragm,
        decode_diaphragms(&mut domain, &input.diaphragms, &node_at)?,
    );
    elements.set(
        ElementKind::JoistFloor,
        decode_joist_floors(&mut domain, &input.joist_floors, &input.nodes, &node_at)?,
    );

    let staged = &input.staged_elements;
    if staged.element_kind.len() != staged.element_index.len() {
        return Err(DecodeError::InvalidRow {
            table: "staged_elements",
            row: 0,
            reason: "elementKind and elementIndex must have one entry per row",
        });
    }
    for (row, (&kind, &index)) in staged
        .element_kind
        .iter()
        .zip(&staged.element_index)
        .enumerate()
    {
        let id = elements.get(kind, index, NDM)?;
        if !domain.stage_element(id) {
            return Err(DecodeError::InvalidRow {
                table: "staged_elements",
                row: row as u32,
                reason: "an element is staged twice",
            });
        }
    }

    drop(node_at); // the opaque closure type keeps `node_ids` borrowed until dropped
    finish(
        domain,
        &input,
        node_ids,
        elements,
        &ModelOutput::default(),
        Vec::new(),
        &wall_plan.pairs,
        |spec| match *spec {
            ElementLoadSpec::Uniform { wx, wy, wz } => {
                Some(ElementLoad3::uniform(wx, wy, wz.unwrap_or(0.0)))
            }
            ElementLoadSpec::ShellPressure { pressure } => Some(ElementLoad3::pressure(pressure)),
            ElementLoadSpec::ShellBody { bx, by, bz } => Some(ElementLoad3::body(bx, by, bz)),
            ElementLoadSpec::FloorPressure { pressure } => Some(ElementLoad3::pressure(pressure)),
            _ => None,
        },
        |case| ElementLoad3 {
            wall: Some(case),
            ..Default::default()
        },
    )
}

fn decode_stud_walls3(
    d: &mut Domain3,
    t: &[StudWallSpec],
    node_table: &NodeTable,
    node: &impl Fn(u32, &'static str) -> Result<Node3Id, DecodeError>,
    cases: &[Vec<Vec<WallLoad>>],
    staged: bool,
) -> Result<Vec<Element3Id>, DecodeError> {
    let mut out = Vec::with_capacity(t.len());
    for (i, r) in t.iter().enumerate() {
        let (corners, stations, layout) = decode_stud_wall_row(node_table, 3, i, r, node)?;
        let wall = StudWall::new3(corners, stations, layout, cases[i].clone())
            .and_then(|w| if staged { w.stage_sheathing() } else { Ok(w) })
            .map_err(|e| stud_wall_error(i, e.to_string()))?;
        out.push(d.add_element(Element3::StudWall(wall)));
    }
    Ok(out)
}
fn decode_diaphragms(
    d: &mut Domain3,
    t: &[crate::input_v1::tables::DiaphragmSpec],
    node: &impl Fn(u32, &'static str) -> Result<Node3Id, DecodeError>,
) -> Result<Vec<Element3Id>, DecodeError> {
    let mut out = Vec::with_capacity(t.len());
    for (i, r) in t.iter().enumerate() {
        let l = &r.layout;
        let laws = l.bays.iter().map(|law| law.map(|x| x.to_core())).collect();
        let nodes = r
            .nodes
            .iter()
            .map(|&x| node(x, "diaphragms"))
            .collect::<Result<Vec<_>, _>>()?;
        let e = Diaphragm::new(
            nodes,
            DiaphragmLayout {
                u: l.u.clone(),
                v: l.v.clone(),
                level: l.level,
                bays: laws,
                ea_u: l.ea_u.clone(),
                ea_v: l.ea_v.clone(),
            },
        )
        .map_err(|reason| DecodeError::InvalidMacroElement {
            table: "diaphragms",
            row: i as u32,
            reason,
        })?;
        out.push(d.add_element(Element3::Diaphragm(e)));
    }
    Ok(out)
}

fn decode_joist_floors(
    d: &mut Domain3,
    t: &[crate::input_v1::tables::JoistFloorSpec],
    node_table: &NodeTable,
    node: &impl Fn(u32, &'static str) -> Result<Node3Id, DecodeError>,
) -> Result<Vec<Element3Id>, DecodeError> {
    let mut out = Vec::with_capacity(t.len());
    for (i, r) in t.iter().enumerate() {
        let floor_node = |x: u32| -> Result<FloorNode<Node3Id>, DecodeError> {
            let id = node(x, "joist_floors")?;
            let k = 3 * x as usize;
            let coords = [
                node_table.coords[k],
                node_table.coords[k + 1],
                node_table.coords[k + 2],
            ];
            Ok(FloorNode { node: id, coords })
        };
        let supports = r
            .supports
            .iter()
            .map(|line| {
                line.iter()
                    .map(|&x| floor_node(x))
                    .collect::<Result<Vec<_>, _>>()
            })
            .collect::<Result<Vec<_>, _>>()?;
        let standing = r
            .standing
            .iter()
            .map(|&x| floor_node(x))
            .collect::<Result<Vec<_>, _>>()?;
        let layout = r.layout();
        let e = JoistFloor::new(layout, supports, standing).map_err(|e| {
            DecodeError::InvalidMacroElement {
                table: "joist_floors",
                row: i as u32,
                reason: e.0,
            }
        })?;
        out.push(d.add_element(Element3::JoistFloor(e)));
    }
    Ok(out)
}

fn resolve_shell_sections(specs: &[ShellSectionSpec]) -> Result<Vec<ShellSection>, DecodeError> {
    specs
        .iter()
        .enumerate()
        .map(|(index, spec)| {
            let ShellSectionSpec::ElasticMembranePlate {
                e,
                nu,
                h,
                rho,
                modifiers,
                mass_rho,
            } = *spec;
            let spec = modifiers.unwrap_or_default();
            let modifiers = ShellModifiers {
                f11: spec.f11.unwrap_or(1.0),
                f22: spec.f22.unwrap_or(1.0),
                f12: spec.f12.unwrap_or(1.0),
                m11: spec.m11.unwrap_or(1.0),
                m22: spec.m22.unwrap_or(1.0),
                m12: spec.m12.unwrap_or(1.0),
                v13: spec.v13.unwrap_or(1.0),
                v23: spec.v23.unwrap_or(1.0),
            };
            ShellSection::elastic_membrane_plate_modified(e, nu, h, rho, modifiers)
                .and_then(|s| match mass_rho {
                    Some(m) => s.with_mass_density(m),
                    None => Ok(s),
                })
                .map_err(|error| DecodeError::InvalidShellSection {
                    index: index as u32,
                    reason: error.message(),
                })
        })
        .collect()
}

fn add_shell3s(
    domain: &mut Domain3,
    table: &Shell3Table,
    node_at: &impl Fn(u32, &'static str) -> Result<Node3Id, DecodeError>,
    sections: &[ShellSection],
) -> Result<Vec<Element3Id>, DecodeError> {
    const TABLE: &str = "shell3s";
    let rows = table.section.len();
    if table.node_ids.len() != 3 * rows {
        return Err(DecodeError::InvalidRow {
            table: TABLE,
            row: 0,
            reason: "nodeIds must have stride 3",
        });
    }
    (0..rows)
        .map(|i| {
            let n = |k: usize| node_at(table.node_ids[3 * i + k], TABLE);
            let section = sections.get(table.section[i] as usize).ok_or(
                DecodeError::UnknownMaterialIndex {
                    table: TABLE,
                    row: table.section[i],
                },
            )?;
            let element = Shell3::new([n(0)?, n(1)?, n(2)?], section.clone());
            Ok(domain.add_element(Element3::Shell3(element)))
        })
        .collect()
}

fn add_shell_t3s(
    domain: &mut Domain3,
    table: &ShellT3Table,
    node_at: &impl Fn(u32, &'static str) -> Result<Node3Id, DecodeError>,
    sections: &[ShellSection],
) -> Result<Vec<Element3Id>, DecodeError> {
    const TABLE: &str = "shell_t3s";
    let rows = table.section.len();
    if table.node_ids.len() != 3 * rows {
        return Err(DecodeError::InvalidRow {
            table: TABLE,
            row: 0,
            reason: "nodeIds must have stride 3",
        });
    }
    if !table.integration.is_empty() && table.integration.len() != rows {
        return Err(DecodeError::InvalidRow {
            table: TABLE,
            row: 0,
            reason: "integration must be empty or have one entry per row",
        });
    }
    if !table.local_x.is_empty() && table.local_x.len() != rows {
        return Err(DecodeError::InvalidRow {
            table: TABLE,
            row: 0,
            reason: "localX must be empty or have one entry per row",
        });
    }
    if let Some(row) = table
        .local_x
        .iter()
        .position(|v| v.iter().any(|c| !c.is_finite()) || v.iter().all(|&c| c == 0.0))
    {
        return Err(DecodeError::InvalidRow {
            table: TABLE,
            row: row as u32,
            reason: "localX must be a finite, nonzero vector",
        });
    }
    (0..rows)
        .map(|i| {
            let n = |k: usize| node_at(table.node_ids[3 * i + k], TABLE);
            let section = sections.get(table.section[i] as usize).ok_or(
                DecodeError::UnknownMaterialIndex {
                    table: TABLE,
                    row: table.section[i],
                },
            )?;
            let mut element = ShellT3::new([n(0)?, n(1)?, n(2)?], section.clone());
            if let Some(&local_x) = table.local_x.get(i) {
                element = element.with_local_x(local_x);
            }
            if let Some(ShellT3IntegrationSpec::Reduced) = table.integration.get(i) {
                element = element.with_integration(ShellT3Integration::Reduced);
            }
            Ok(domain.add_element(Element3::ShellT3(element)))
        })
        .collect()
}

fn add_shell4s(
    domain: &mut Domain3,
    table: &Shell4Table,
    node_at: &impl Fn(u32, &'static str) -> Result<Node3Id, DecodeError>,
    sections: &[ShellSection],
) -> Result<Vec<Element3Id>, DecodeError> {
    const TABLE: &str = "shell4s";
    let rows = table.section.len();
    if table.node_ids.len() != 4 * rows {
        return Err(DecodeError::InvalidRow {
            table: TABLE,
            row: 0,
            reason: "nodeIds must have stride 4",
        });
    }
    (0..rows)
        .map(|i| {
            let n = |k: usize| node_at(table.node_ids[4 * i + k], TABLE);
            let section = sections.get(table.section[i] as usize).ok_or(
                DecodeError::UnknownMaterialIndex {
                    table: TABLE,
                    row: table.section[i],
                },
            )?;
            let element = Shell4::new([n(0)?, n(1)?, n(2)?, n(3)?], section.clone());
            Ok(domain.add_element(Element3::Shell4(element)))
        })
        .collect()
}

fn add_fiber_walls(
    domain: &mut Domain3,
    input: &CarapaceInputV1,
    node_at: &impl Fn(u32, &'static str) -> Result<Node3Id, DecodeError>,
    material_at: &impl Fn(u32, &'static str) -> Result<Material, DecodeError>,
) -> Result<Vec<Element3Id>, DecodeError> {
    const TABLE: &str = "fiber_walls";
    let table = &input.fiber_walls;
    let rows = table.fiber_section.len();
    let invalid = |row: usize, reason: &'static str| DecodeError::InvalidRow {
        table: TABLE,
        row: row as u32,
        reason,
    };
    if table.node_ids.len() != 4 * rows {
        return Err(invalid(0, "nodeIds must have stride 4"));
    }
    if table.shear_stiffness.len() != rows
        || table.transverse_stiffness.len() != rows
        || table.out_of_plane.len() != rows
    {
        return Err(invalid(0, "every column must have one entry per row"));
    }
    if !table.p_delta.is_empty() && table.p_delta.len() != rows {
        return Err(invalid(0, "pDelta must be empty or have one entry per row"));
    }
    (0..rows)
        .map(|i| {
            let n = |k: usize| node_at(table.node_ids[4 * i + k], TABLE);
            let fibers = build_fiber_section(
                &input.fibers,
                table.fiber_section[i],
                material_at,
                |f, material| {
                    (
                        input.fibers.z.get(f).copied().unwrap_or(0.0),
                        Fiber::new(input.fibers.y[f], input.fibers.area[f], material),
                    )
                },
            )?;
            if fibers.iter().any(|(z, _)| *z != 0.0) {
                return Err(invalid(
                    i,
                    "a wall's fibers lie on the panel's centre line (z = 0)",
                ));
            }
            let [tb, e, tt, nu] = table.out_of_plane[i];
            let wall = FiberWall::new(
                [n(0)?, n(1)?, n(2)?, n(3)?],
                FiberSection::new(fibers.into_iter().map(|(_, f)| f).collect()),
                table.shear_stiffness[i],
                table.transverse_stiffness[i],
                WallOutOfPlane {
                    bending_thickness: tb,
                    e,
                    torsion_thickness: tt,
                    nu,
                },
            )
            .with_p_delta(table.p_delta.get(i).copied().unwrap_or(false));
            Ok(domain.add_element(Element3::FiberWall(wall)))
        })
        .collect()
}

fn add_zero_lengths(
    domain: &mut Domain3,
    table: &ZeroLengthTable,
    node_at: &impl Fn(u32, &'static str) -> Result<Node3Id, DecodeError>,
    material_at: &impl Fn(u32, &'static str) -> Result<Material, DecodeError>,
) -> Result<Vec<Element3Id>, DecodeError> {
    const TABLE: &str = "zero_lengths";
    let rows = table.node_i.len();
    let materials_by_row = materials_by_row(&table.materials, rows, TABLE)?;
    let friction_by_row = friction_by_row(&table.friction, rows, 2, TABLE)?;
    let orientation_by_row = orientations_by_row(&table.orient, rows, NDM, TABLE)?;

    let mut ids = Vec::with_capacity(rows);
    #[allow(clippy::needless_range_loop)]
    // parallel-indexes node_i/node_j/materials_by_row/friction_by_row/orientation_by_row
    for i in 0..rows {
        let mut element = ZeroLength3::new(
            node_at(table.node_i[i], TABLE)?,
            node_at(table.node_j[i], TABLE)?,
        );
        for &(dof, material_index) in &materials_by_row[i] {
            element = element.with_material(dof as usize, material_at(material_index, TABLE)?);
        }
        if let Some(friction) = friction_by_row[i] {
            element = element.with_friction(Friction3::new(
                friction.normal_dof as usize,
                [
                    friction.shear_dofs[0] as usize,
                    friction.shear_dofs[1] as usize,
                ],
                friction.mu,
                friction.k0,
                friction.b,
            ));
        }
        if let Some(orientation) = orientation_by_row[i] {
            element = element.with_orientation(orientation);
        }
        ids.push(domain.add_element(Element3::ZeroLength3(element)));
    }
    Ok(ids)
}

fn add_zero_length_sections(
    domain: &mut Domain3,
    table: &ZeroLengthSectionTable,
    node_at: &impl Fn(u32, &'static str) -> Result<Node3Id, DecodeError>,
    material_at: &impl Fn(u32, &'static str) -> Result<Material, DecodeError>,
    fiber_section_at: &impl Fn(u32) -> Result<Vec<Fiber3>, DecodeError>,
) -> Result<Vec<Element3Id>, DecodeError> {
    const TABLE: &str = "zero_length_sections";
    let rows = table.node_i.len();
    let materials_by_row = materials_by_row(&table.materials, rows, TABLE)?;
    let orientation_by_row = orientations_by_row(&table.orient, rows, NDM, TABLE)?;

    let mut ids = Vec::with_capacity(rows);
    #[allow(clippy::needless_range_loop)]
    // parallel-indexes node_i/node_j/fiber_section/materials_by_row/orientation_by_row
    for i in 0..rows {
        let section = FiberSection3::new(fiber_section_at(table.fiber_section[i])?);
        let mut element = ZeroLengthSection3::new(
            node_at(table.node_i[i], TABLE)?,
            node_at(table.node_j[i], TABLE)?,
            section,
        );
        for &(dof, material_index) in &materials_by_row[i] {
            element = element.with_material(dof as usize, material_at(material_index, TABLE)?);
        }
        if let Some(orientation) = orientation_by_row[i] {
            element = element.with_orientation(orientation);
        }
        ids.push(domain.add_element(Element3::ZeroLengthSection3(element)));
    }
    Ok(ids)
}

fn transform_of(spec: TransformSpec3) -> GeomTransf3 {
    match spec {
        TransformSpec3::Linear3 { vec_xz } => GeomTransf3::linear(vec_xz),
        TransformSpec3::PDelta3 { vec_xz } => GeomTransf3::p_delta(vec_xz),
    }
}
