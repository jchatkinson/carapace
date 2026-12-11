// Extra autoMesh calls for paths PySees' own tests do not reach (see README.md here); runs inside PySees only.
import { it } from 'vitest'
import type { ModelWrite } from '@/app/lib/modelWrite'
import { modelFromWrites } from '@/app/lib/commands/testkit'
import { withAutoMesh } from './autoMesh'
import type { AreaArgs } from './areas'

type XYZ = [number, number, number]
function build(pts: XYZ[], areas: { id: number; nodes: number[]; args?: Partial<AreaArgs> }[], members: { id: number; nodes: [number, number]; autoMesh?: object }[] = []) {
  const writes: ModelWrite[] = [{ kind: 'section', entity: { id: 1, secType: 'ElasticMembranePlateSection', args: { secTag: 1, eMod: 30e3, nu: 0.2, h: 0.2, rho: 0 }, children: [] } }]
  writes.push({ kind: 'geomTransf', entity: { id: 1, transfType: 'Linear', args: { transfTag: 1, vecxz: [0, 0, 1] } } } as ModelWrite)
  pts.forEach((p, i) => writes.push({ kind: 'node', entity: { id: i + 1, coords: p } }))
  for (const a of areas) writes.push({ kind: 'element', entity: { id: a.id, eleType: 'area', nodes: a.nodes, args: { secTag: 1, meshSize: 1, ...a.args } } })
  for (const m of members) writes.push({ kind: 'element', entity: { id: m.id, eleType: 'elasticBeamColumn', nodes: m.nodes, args: { A: 1, E: 1, G: 1, J: 1, Iy: 1, Iz: 1, transfTag: 1, ...(m.autoMesh ? { autoMesh: m.autoMesh } : {}) } } })
  return modelFromWrites(3, 6, writes)
}
const rect = (x0: number, y0: number, x1: number, y1: number, z: number): XYZ[] => [[x0, y0, z], [x1, y0, z], [x1, y1, z], [x0, y1, z]]

it('skew trapezoid in quad mode (5- and 6-corner pieces)', () => { withAutoMesh(build([[0, 0, 0], [10, 0, 0], [10, 1, 0], [0, 6, 0]], [{ id: 10, nodes: [1, 2, 3, 4], args: { meshSize: 2 } }])) })
it('rotated mesh lines at 30 degrees, quads', () => { withAutoMesh(build(rect(0, 0, 7, 5, 1), [{ id: 10, nodes: [1, 2, 3, 4], args: { meshSize: 1.3, meshAngle: 30 } }])) })
it('rotated mesh lines at 20 degrees, triangles, with an opening', () => { withAutoMesh(build([...rect(0, 0, 8, 6, 0), ...rect(2, 2, 4, 3.5, 0)], [{ id: 10, nodes: [1, 2, 3, 4, 5, 6, 7, 8], args: { meshSize: 1, meshAngle: 20, shellType: 'tri', openings: [4] } }])) })
it('skew opening in a slab', () => { withAutoMesh(build([...rect(0, 0, 8, 6, 0), [3, 1, 0], [5, 2.5, 0], [4, 4.5, 0], [2, 3, 0]], [{ id: 10, nodes: [1, 2, 3, 4, 5, 6, 7, 8], args: { meshSize: 0.9, openings: [4] } }])) })
it('self-crossing outline', () => { withAutoMesh(build([[0, 0, 0], [4, 0, 0], [0, 3, 0], [3, 5, 0]], [{ id: 10, nodes: [1, 2, 3, 4] }])) })
it('collinear outline and no mesh size', () => { withAutoMesh(build([[0, 0, 0], [1, 0, 0], [2, 0, 0], ...rect(0, 1, 2, 2, 0)], [{ id: 10, nodes: [1, 2, 3] }, { id: 11, nodes: [4, 5, 6, 7], args: { meshSize: 0 } }])) })
it('sliver area makes no shells', () => { withAutoMesh(build(rect(0, 0, 10, 0.000004, 0), [{ id: 10, nodes: [1, 2, 3, 4] }])) })
it('coplanar areas with different mesh angles', () => { withAutoMesh(build([...rect(0, 0, 4, 3, 2), ...rect(4, 0, 7, 3, 2)], [{ id: 10, nodes: [1, 2, 3, 4], args: { meshAngle: 0 } }, { id: 11, nodes: [5, 6, 7, 8], args: { meshAngle: 15 } }])) })
it('skew wall through a slab with crossing members and a column', () => {
  const pts: XYZ[] = [...rect(0, 0, 9, 7, 3), [1, 1.2, 0], [8, 5.9, 0], [8, 5.9, 6], [1, 1.2, 6], [2, 6, 3], [7.5, 0.5, 3], [4.5, 3.5, 0], [4.5, 3.5, 5], [0.5, 4, 3], [8.5, 2, 3]]
  withAutoMesh(build(pts, [{ id: 10, nodes: [1, 2, 3, 4], args: { meshSize: 1.1 } }, { id: 11, nodes: [5, 6, 7, 8], args: { meshSize: 0.8 } }], [
    { id: 20, nodes: [9, 10] }, { id: 21, nodes: [11, 12] }, { id: 22, nodes: [13, 14], autoMesh: { atIntersections: true } },
  ]))
})
it('crossing auto-meshed members with a maximum length, then a slab', () => {
  const pts: XYZ[] = [...rect(0, 0, 6, 6, 0), [0, 0.5, 0], [6, 5.3, 0], [0.7, 6, 0], [5.1, 0, 0], [3, 3, -2], [3, 3, 2]]
  withAutoMesh(build(pts, [{ id: 10, nodes: [1, 2, 3, 4], args: { meshSize: 1.5 } }], [
    { id: 20, nodes: [5, 6], autoMesh: { atIntersections: true, maxLength: 1.2 } }, { id: 21, nodes: [7, 8], autoMesh: { atIntersections: true } }, { id: 22, nodes: [9, 10], autoMesh: { maxLength: 0.7 } },
  ]))
})
it('large coordinates, inclined plane, L-shape with an angle', () => {
  const o = [1234.567, 890.123, 33.3], s = 0.3
  const p = (x: number, y: number): XYZ => [o[0] + x, o[1] + y, o[2] + s * y]
  withAutoMesh(build([p(0, 0), p(6, 0), p(6, 2), p(2.5, 2), p(2.5, 5), p(0, 5)], [{ id: 10, nodes: [1, 2, 3, 4, 5, 6], args: { meshSize: 0.7, meshAngle: 12 } }]))
})
it('box of four walls and a roof with openings', () => {
  const pts: XYZ[] = [[0, 0, 0], [5, 0, 0], [5, 4, 0], [0, 4, 0], [0, 0, 3], [5, 0, 3], [5, 4, 3], [0, 4, 3], [1, 0, 0.8], [2.2, 0, 0.8], [2.2, 0, 2.1], [1, 0, 2.1], [3, 1.5, 3], [4, 1.5, 3], [4, 2.7, 3], [3, 2.7, 3]]
  withAutoMesh(build(pts, [
    { id: 10, nodes: [1, 2, 6, 5, 9, 10, 11, 12], args: { meshSize: 0.6, openings: [4] } }, { id: 11, nodes: [2, 3, 7, 6], args: { meshSize: 0.7 } },
    { id: 12, nodes: [3, 4, 8, 7], args: { meshSize: 0.6, shellType: 'tri' } }, { id: 13, nodes: [4, 1, 5, 8], args: { meshSize: 0.5 } },
    { id: 14, nodes: [5, 6, 7, 8, 13, 14, 15, 16], args: { meshSize: 0.65, openings: [4] } },
  ]))
})
