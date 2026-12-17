// PPD-14 JanusGraph schema. Idempotent: run it on every setup.
// Executed by graph/schema.py on the Gremlin Server, where `graph` is bound.
import org.janusgraph.core.Cardinality
import org.janusgraph.core.Multiplicity
import org.janusgraph.core.schema.SchemaAction
import org.janusgraph.core.schema.SchemaStatus
import org.janusgraph.graphdb.database.management.ManagementSystem

mgmt = graph.openManagement()

// Property keys
if (!mgmt.containsPropertyKey('uniprot_id')) {
    mgmt.makePropertyKey('uniprot_id').dataType(String.class).cardinality(Cardinality.SINGLE).make()
}
if (!mgmt.containsPropertyKey('gene_name')) {
    mgmt.makePropertyKey('gene_name').dataType(String.class).cardinality(Cardinality.SINGLE).make()
}
if (!mgmt.containsPropertyKey('in_mvp')) {
    mgmt.makePropertyKey('in_mvp').dataType(Boolean.class).cardinality(Cardinality.SINGLE).make()
}
if (!mgmt.containsPropertyKey('score')) {
    mgmt.makePropertyKey('score').dataType(Integer.class).cardinality(Cardinality.SINGLE).make()
}

// Vertex and edge labels
if (!mgmt.containsVertexLabel('Protein')) {
    mgmt.makeVertexLabel('Protein').make()
}
if (!mgmt.containsEdgeLabel('INTERACTS_WITH')) {
    mgmt.makeEdgeLabel('INTERACTS_WITH').multiplicity(Multiplicity.MULTI).make()
}

// Unique composite index on uniprot_id (also used by has('uniprot_id', ...))
created = false
if (!mgmt.containsGraphIndex('byUniprotId')) {
    uniprotId = mgmt.getPropertyKey('uniprot_id')
    mgmt.buildIndex('byUniprotId', Vertex.class).addKey(uniprotId).unique().buildCompositeIndex()
    created = true
}
mgmt.commit()

if (created) {
    mgmt = graph.openManagement()
    mgmt.updateIndex(mgmt.getGraphIndex('byUniprotId'), SchemaAction.REINDEX).get()
    mgmt.commit()
    ManagementSystem.awaitGraphIndexStatus(graph, 'byUniprotId')
        .status(SchemaStatus.ENABLED).timeout(60, java.time.temporal.ChronoUnit.SECONDS).call()
}

// Return a short summary of what exists now.
mgmt = graph.openManagement()
summary = []
summary << ('vertexLabel Protein=' + mgmt.containsVertexLabel('Protein'))
summary << ('edgeLabel INTERACTS_WITH=' + mgmt.containsEdgeLabel('INTERACTS_WITH'))
summary << ('propertyKeys=' + ['uniprot_id', 'gene_name', 'in_mvp', 'score'].findAll { mgmt.containsPropertyKey(it) })
summary << ('indexes=' + mgmt.getGraphIndexes(Vertex.class).collect { it.name() })
summary << ('byUniprotId status=' + mgmt.getGraphIndex('byUniprotId').getIndexStatus(mgmt.getPropertyKey('uniprot_id')).toString())
mgmt.rollback()
summary
