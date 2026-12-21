class Polyphemus
  class BulkAttributeLoaderManifest < Polyphemus::WorkflowManifest

    def self.as_json
      {
        name: 'bulk attribute',
        schema: {
                  "$schema": "http://json-schema.org/draft-07/schema#",
                  title: "Bulk Attribute Loader",
                  description: "This loader bulk loads values into attributes.",
                  definitions: {
                    bulk_attribute_model: {
                      type: "object",
                      properties: {
                        scripts: {
                          type: "array",
                          items: {
                            oneOf: [
                              { "$ref": "#/definitions/bulk_attribute_script" }
                            ]
                          }
                        }
                      },
                      additionalProperties: false
                    },
                    bulk_attribute_script: {
                      type: "object",
                      properties: {
                        attribute_name: {
                          type: "string",
                        },
                        identifier_match: {
                          type: "string",
                        },
                        value: {
                          type: "string",
                        }
                      }
                    }
                  },
                  type: "object",
                  properties: {
                    models: {
                      type: "object",
                      additionalProperties: {
                        "$ref": "#/definitions/bulk_attribute_model"
                      }
                    }
                  }
        },
        runtime_params: {
          commit: {
            type: 'boolean',
            description: 'Commit results to Magma',
            default: false
          },
          debug: {
            type: 'boolean',
            description: 'Include more information in the run log, e.g. all identifiers even when there are many',
            default: false
          }
        },
        workflow_path: '/app/workflows/argo/bulk_attribute_loader/workflow.yaml'
      }
    end

    def validate
    end

  end
end
