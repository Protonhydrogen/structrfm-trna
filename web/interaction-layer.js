import {selectionFor} from './tertiary-core.js';

/** Native Mol* StructureFocusRepresentation, as used by the RCSB viewer.
 * Chemistry, geometry, interaction categories, colors and dashed cylinders all
 * use built-in defaults. No atom-name/distance heuristic or canvas overlay.
 */
export class InteractionLayer{
 constructor(viewer,_stage,lib=globalThis.window?.molstar?.lib){this.viewer=viewer;this.lib=lib;this.active=false;this.current=null}
 setEnabled(value){this.active=!!value;if(!this.active)this.clear()}
 update(structure,record,index){
  if(!this.active||!structure||!record||!Number.isInteger(index)){this.clear();return false}
  const selector=selectionFor(record,index);if(!selector){this.clear();return false}
  const Loci=this.lib.structure.StructureElement.Loci,loci=Loci.fromSchema(structure,selector);
  if(Loci.isEmpty(loci)){this.clear();return false}
  this.viewer.plugin.managers.structure.focus.setFromLoci(loci);this.current={structure,id:record.id,index};return true;
 }
 clear(){this.viewer.plugin.managers.structure.focus.clear();this.current=null}
 destroy(){this.active=false;this.clear()}
}
