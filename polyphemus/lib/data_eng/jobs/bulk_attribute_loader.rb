require_relative 'etl_job'

class BulkAttributeLoaderJob < Polyphemus::ETLJob
  include WithEtnaClients
  include WithLogger

  def project_name
    config['project_name']
  end

  def workflow_config_id
    config['config_id']
  end

  def workflow_version
    config['version_number']
  end

  def pre(context)
    true
  end

  # Process method containing the main File Discovery ETL logic
  def process(context)
    ### Run the Job!
    summary = ''
    puts summary
  end

  # Needed?
  def post(context)
    polyphemus_client.update_run(project_name, run_id, {
      name: workflow_name,
      config_id: workflow_config_id,
      version_number: workflow_version,
      state: {}
    })
  end
end
