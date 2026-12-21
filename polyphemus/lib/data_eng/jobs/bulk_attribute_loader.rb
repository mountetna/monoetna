require_relative 'etl_job'

class BulkAttributeLoaderJob < Polyphemus::ETLJob
  include WithEtnaClients
  include WithLogger

  SUPPORTED_ATTRIBUTE_TYPES = ['boolean', 'float', 'integer', 'string']
  SUMMARY_ID_LIMIT = 6

  def project_name
    config['project_name']
  end

  def workflow_config_id
    config['config_id']
  end

  def workflow_version
    config['version_number']
  end

  def loader_config
    @loader_config ||= stringify_keys(config['config'] || {})
  end

  def runtime_params
    raw = runtime_config.is_a?(Hash) ? (runtime_config['config'] || runtime_config[:config]) : nil
    @runtime_params ||= stringify_keys(raw || {})
  end

  def commit?
    !!runtime_params['commit']
  end

  def debug?
    !!runtime_params['debug']
  end

  def pre(context)
    true
  end

  # Apply each configured script: set attribute_name to value on records
  # whose identifier matches identifier_match.
  # Note: An empty pattern matches every identifier, matching the workflow
  #   form's test dialog, but we design to require '.+' to ensure that's as active
  #   decision rather than an accidentally not-filled 'identifier_match'.
  def process(context)
    errors = []
    script_reports = []
    update = Etna::Clients::Magma::UpdateRequest.new(
      project_name: project_name,
      dry_run: !commit?
    )

    models_config.each do |model_name, model_config|
      model = project_models.model(model_name)
      scripts = model_scripts(model_config)

      unless model
        errors << "Model #{model_name} is not defined for project #{project_name}."
        next
      end

      scripts.each_with_index do |script, index|
        result = run_script(update, model, model_name, stringify_keys(script), index)
        if result[:error]
          errors << result[:error]
        else
          script_reports << result
        end
      end
    end

    if errors.empty? && !update.revisions.empty?
      magma_client.update_json(update, 100)
    end

    summary = format_summary(script_reports, errors)
    puts summary
    context[:summary] = summary

    raise errors.join("\n") unless errors.empty?
  end

  def post(context)
    polyphemus_client.update_run(project_name, run_id, {
      name: workflow_name,
      config_id: workflow_config_id,
      version_number: workflow_version,
      state: {}
    })
  end

  private

  def models_config
    stringify_keys(loader_config['models'] || {})
  end

  def model_scripts(model_config)
    return [] unless model_config.is_a?(Hash)
    Array(stringify_keys(model_config)['scripts']).select { |script| script.is_a?(Hash) }
  end

  def project_models
    @project_models ||= magma_client.retrieve(
      Etna::Clients::Magma::RetrievalRequest.new(
        project_name: project_name,
        model_name: 'all',
        record_names: [],
        attribute_names: 'identifier',
        hide_templates: false
      )
    ).models
  end

  def run_script(update, model, model_name, script, index)
    label = "#{model_name} script #{index + 1}"
    attribute_name = script['attribute_name'].to_s
    identifier_match = script['identifier_match'].to_s
    value = script['value'].to_s

    if attribute_name.empty?
      return { error: "#{label} is missing attribute_name." }
    end
    if identifier_match.empty?
      return { error: "#{label} is missing identifier_match. *Use '.+' when intending to match all identifiers.*" }
    end

    attribute = model.template.attributes.attribute(attribute_name)
    unless attribute
      return { error: "#{label} attribute '#{attribute_name}' is not defined on #{model_name}." }
    end

    type = attribute.attribute_type.to_s
    unless SUPPORTED_ATTRIBUTE_TYPES.include?(type)
      return { error: "#{label} attribute '#{attribute_name}' has type #{type}, which this loader does not set." }
    end
    value_use = cast_value(value, type)

    begin
      response = magma_client.query(
        Etna::Clients::Magma::QueryRequest.new(
          project_name: project_name,
          query: [model_name, ["::identifier", "::matches", identifier_match], "::all", attribute_name]
        )
      )
    rescue Etna::Error => e
      return { error: "#{label} records query failed with error: #{e.message}" }
    end

    unchanged = []
    changes = []
    Array(response.answer).each do |answer|
      id = answer[0]
      current = answer[1]
      current = current[0] if current.is_a?(Array)
      if current == value_use
        unchanged << id
      else
        changes << id
      end
    end
    changes.each do |id|
      update.update_revision(model_name, id, { attribute_name => value_use })
    end

    return {
      'model_name' => model_name,
      'label' => label,
      'attribute_name' => attribute_name,
      'value' => value_use,
      'unchanged_targets' => unchanged,
      'change_targets' => changes
    }
  end

  def cast_value(value, type)
    text = value.nil? ? '' : value.to_s
    case type
    when 'boolean'
      return nil if text.strip.empty?

      case text.strip.downcase
      when 'true', 't', 'yes', 'y', '1'
        true
      when 'false', 'f', 'no', 'n', '0'
        false
      else
        value
      end
    when 'integer'
      return nil if text.strip.empty?

      Integer(text)
    when 'float'
      return nil if text.strip.empty?

      Float(text)
    else
      text
    end
  rescue ArgumentError
    value
  end

  def format_summary(script_reports, errors)
    lines = []
    lines << '==============================='
    lines << "Project: #{project_name}"
    lines << commit_line(errors)

    unless errors.empty?
      lines << '-------------------------------'
      lines << 'Errors:'
      errors.each { |error| lines << "  #{error}" }
    end

    script_reports.group_by { |report| report['model_name'] }.each do |model_name, reports|
      lines << '-------------------------------'
      lines << "For #{model_name} model:"
      reports.each do |report|
        lines << "  #{report['label']}:"
        if report['change_targets'].length > 0
          lines << "    #{report['change_targets'].length} matched record(s) had '#{report['attribute_name']}' UPDATED to '#{report['value']}'"
          if !debug? && report['change_targets'].length > SUMMARY_ID_LIMIT
            lines << "      Identifiers: #{report['change_targets'].take(SUMMARY_ID_LIMIT).join(', ')}, ..."
          else
            lines << "      Identifiers: #{report['change_targets'].join(', ')}"
          end
        end
        if report['unchanged_targets'].length > 0
          lines << "    #{report['unchanged_targets'].length} matched record(s) UNCHANGED; '#{report['attribute_name']}' already matched '#{report['value']}'"
          if !debug? && report['unchanged_targets'].length > SUMMARY_ID_LIMIT
            lines << "      Identifiers: #{report['unchanged_targets'].take(SUMMARY_ID_LIMIT).join(', ')}, ..."
          else
            lines << "      Identifiers: #{report['unchanged_targets'].join(', ')}"
          end
        end
      end
    end

    lines << '==============================='
    "#{lines.join("\n")}\n"
  end

  def commit_line(errors)
    if !errors.empty?
      'Committed to Magma: false (ERROR, nothing was saved)'
    elsif commit?
      'Committed to Magma: true (your changes are saved to Magma)'
    else
      'Committed to Magma: false (your changes are NOT saved to Magma - DRY RUN)'
    end
  end

  def stringify_keys(hash)
    return {} unless hash.is_a?(Hash)

    hash.each_with_object({}) do |(key, value), out|
      out[key.to_s] = value
    end
  end
end
