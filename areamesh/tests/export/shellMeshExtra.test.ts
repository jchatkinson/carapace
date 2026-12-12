// Extra meshShells calls for paths PySees' own tests do not reach (see README.md here); runs inside PySees only.
import { it } from 'vitest'
import type { ModelWrite } from '@/app/lib/modelWrite'
import { modelFromWrites } from '@/app/lib/commands/testkit'
import { meshShells, type MeshOptions } from './meshShells'

type XYZ = [number, number, number]
const opts = (o: Partial<MeshOptions>): MeshOptions => ({ mode: 'divide', n: 2, size: 1, shape: 'quad', connect: false, ...o })
function build(pts: XYZ[], shells: number[][], members: [number, number][] = [], ndm = 3) {
  const writes: ModelWrite[] = [{ kind: 'section', entity: { id: 1, secType: 'ElasticMembranePlateSection', args: { secTag: 1, eMod: 3e4, nu: 0.2, h: 0.2, rho: 0 }, children: [] } }]
  pts.forEach((p, i) => writes.push({ kind: 'node', entity: { id: i + 1, coords: ndm === 3 ? p : p.slice(0, 2) } }))
  shells.forEach((nodes, i) => writes.push({ kind: 'element', entity: { id: i + 1, eleType: nodes.length === 4 ? 'ShellMITC4' : 'ShellDKGT', nodes, args: { secTag: 1 } } }))
  members.forEach((nodes, i) => writes.push({ kind: 'element', entity: { id: 100 + i, eleType: 'Truss', nodes, args: { A: 1, matTag: 1 } } }))
  return modelFromWrites(ndm as 2 | 3, ndm === 3 ? 6 : 3, writes)
}

it('warped quad to a size, triangles', () => { meshShells(build([[0, 0, 0], [5, 0, 0.6], [5.5, 3, 0], [0.4, 2.8, 0.9]], [[1, 2, 3, 4]]), [1], opts({ mode: 'size', size: 0.9, shape: 'tri' })) })
it('skew quad and a triangle, odd divisions', () => { meshShells(build([[0, 0, 0], [4, 0.5, 0], [4.5, 3.5, 0], [-0.5, 3, 0], [7, 2, 0]], [[1, 2, 3, 4], [2, 5, 3]]), [1, 2], opts({ n: 3 })) })
it('triangles to a size with a shared partial edge', () => {
  meshShells(build([[0, 0, 0], [6, 0, 0], [6, 4, 0], [0, 4, 0], [6, 2, 0], [9, 1, 0], [8, 4, 0]], [[1, 2, 3, 4], [2, 6, 5], [5, 6, 7, 3]]), [1, 2, 3], opts({ mode: 'size', size: 0.8 }))
})
it('connect with skew members in the plane, a crossing column, nodes inside and a short member', () => {
  const pts: XYZ[] = [[0, 0, 0], [5, 0, 0], [5, 4, 0], [0, 4, 0], [-1, 0.7, 0], [6, 3.1, 0], [2.2, 1.9, -2], [2.2, 1.9, 2], [3.7, 0.6, 0], [1, 1, 5], [1, 1, 5.0000000001], [0.5, 4, 0], [4.5, 4, 0]]
  meshShells(build(pts, [[1, 2, 3, 4]], [[5, 6], [7, 8], [10, 11], [12, 13]]), [1], opts({ mode: 'size', size: 0.7, connect: true }))
})
it('connect across two shells at an angle (a fold), with a hanging neighbour', () => {
  const pts: XYZ[] = [[0, 0, 0], [4, 0, 0], [4, 3, 0], [0, 3, 0], [4, 0, 3], [4, 3, 3], [0, 3, 3], [1.5, 3, 1.2], [2.5, 3, 0]]
  meshShells(build(pts, [[1, 2, 3, 4], [2, 5, 6, 3], [4, 3, 6, 7]], [[8, 9]]), [1, 2], opts({ n: 4, connect: true, shape: 'tri' }))
})
it('a 2D model', () => { meshShells(build([[0, 0, 0], [3, 0, 0], [3, 2, 0], [0, 2, 0]], [[1, 2, 3, 4]], [], 2), [1], opts({ n: 3 })) })
